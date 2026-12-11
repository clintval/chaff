//! Score each somatic call against library-preparation artifacts, learn the
//! artifact priors, and write the annotated calls.
//!
//! The VCF and the BAM are merge-joined in coordinate order: each call asks
//! the [`Evidence`] for the molecules at its position, so neither file needs an
//! index. Learning a prior needs every call's likelihood ratio before any
//! posterior is known, so the VCF is read twice: once to score the calls and
//! once to write them.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

use anyhow::{anyhow, bail, Context as _, Result};
use clap::ValueEnum;
use log::info;
use noodles::core::Position;
use noodles::vcf;
use noodles::vcf::header::record::value::map::info::{Number, Type};
use noodles::vcf::variant::record_buf::info::field::value::Array;
use noodles::vcf::variant::record_buf::info::field::Value;
use noodles::vcf::variant::record_buf::Filters;
use noodles::vcf::variant::RecordBuf;
use streampile::{RecordSource, StreamingPileupBuilder};

use crate::call::{Genotype, Skip};
use crate::classes::{sbs6, sbs6_of, Context};
use crate::copied_damage::{CopiedDamage, DamageSite};
use crate::evidence::{Evidence, Molecule, PendingLibrary, PileupEvidence, PileupOptions};
use crate::io::{add_filter, add_info, significant, vcf_float, VariantReader, VariantWriter};
use crate::metrics::{null_fraction, write_metrics, StratumMetrics};
use crate::model::{CopiedDamagePrior, Distance, Model};
use crate::parent::{
    combine, parents, Parent, Parents, Weighed, INFO as PARENT_INFO, INFO_WEIGHT as WEIGHT_INFO,
    MAX_STRAY_MOLECULES, MIN_ALLELE_SHARE, MIN_PARENT_MOLECULES,
};
use crate::prior::{
    fgbio_artifact_prior, learn_artifact_fraction, learn_scale, posterior_mutation, BetaPrior,
    FILTER_PRIOR, STRATUM_PRIOR_STRENGTH,
};
use crate::read_end::{is_filtered, ATailing, Distances, EndRepairFillIn, ReferencePool, Score};
use crate::reference::Reference;
use crate::simplex::{germline, profile_library, Chance, LibraryProfile, MIN_CHANCE_CHANGES};
use crate::spectrum::{channel, Spectrum};

/// One of the artifact filters.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord, ValueEnum)]
pub enum FilterKind {
    /// Damage copied onto the other strand before strand tagging.
    CopiedDamage,
    /// Adenines added to an over-digested recessed 3' end during A-tailing.
    ATailing,
    /// Errors in a recessed 3' end that end repair fills in.
    EndRepairFillIn,
}

impl FilterKind {
    /// Every filter, in output order.
    pub const ALL: [FilterKind; 3] = [
        FilterKind::CopiedDamage,
        FilterKind::ATailing,
        FilterKind::EndRepairFillIn,
    ];

    /// The FILTER the filter applies.
    pub fn filter_id(self) -> &'static str {
        match self {
            FilterKind::CopiedDamage => CopiedDamage::FILTER,
            FilterKind::ATailing => ATailing::FILTER,
            FilterKind::EndRepairFillIn => EndRepairFillIn::FILTER,
        }
    }

    /// The INFO key of the posterior probability of a true mutation.
    pub fn posterior_id(self) -> &'static str {
        match self {
            FilterKind::CopiedDamage => CopiedDamage::INFO_POSTERIOR,
            FilterKind::ATailing => ATailing::INFO,
            FilterKind::EndRepairFillIn => EndRepairFillIn::INFO,
        }
    }

    /// The IDs of every INFO field the filter writes.
    pub fn info_ids(self) -> &'static [&'static str] {
        match self {
            FilterKind::CopiedDamage => &[
                CopiedDamage::INFO_POSTERIOR,
                CopiedDamage::INFO_RATIO,
                CopiedDamage::INFO_ALT,
                CopiedDamage::INFO_REF,
                WEIGHT_INFO,
            ],
            FilterKind::ATailing => &[ATailing::INFO],
            FilterKind::EndRepairFillIn => &[EndRepairFillIn::INFO],
        }
    }

    /// Whether the filter scores a genotype.
    pub fn applies_to(self, gt: &Genotype) -> bool {
        match self {
            FilterKind::CopiedDamage => CopiedDamage::applies_to(gt),
            FilterKind::ATailing => ATailing::applies_to(gt),
            FilterKind::EndRepairFillIn => EndRepairFillIn::applies_to(gt),
        }
    }

    /// The posterior at or below which the filter's FILTER is applied.
    pub fn threshold(self, options: &FilterOptions) -> Option<f64> {
        match self {
            FilterKind::CopiedDamage => options.copied_damage_threshold,
            FilterKind::ATailing => options.a_tailing_threshold,
            FilterKind::EndRepairFillIn => options.end_repair_fill_in_threshold,
        }
    }

    /// Every stratum the filter can score a call in: each damage class in
    /// each context for copied damage, and the substitutions of the calls
    /// the others score.
    pub fn strata(self, options: &FilterOptions) -> Vec<String> {
        match self {
            FilterKind::CopiedDamage => options.copied_damage.strata(),
            FilterKind::ATailing => sbs6_of(|alt| matches!(alt, b'A' | b'T')),
            FilterKind::EndRepairFillIn => sbs6_of(|_| true),
        }
    }

    /// The IDs of the command-line arguments only this filter reads, so naming
    /// one while `--filters` leaves the filter out is a usage error; the
    /// reference is also read by `--spectrum`, which allows it.
    pub fn arguments(self) -> &'static [&'static str] {
        match self {
            FilterKind::CopiedDamage => &[
                "reference",
                "copied_damage_classes",
                "copied_damage_distance",
                "copied_damage_prior",
                "copied_damage_threshold",
            ],
            FilterKind::ATailing => &["a_tailing_distance", "a_tailing_threshold"],
            FilterKind::EndRepairFillIn => &[
                "end_repair_fill_in_distance",
                "end_repair_fill_in_threshold",
            ],
        }
    }
}

impl fmt::Display for FilterKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FilterKind::CopiedDamage => write!(f, "copied-damage"),
            FilterKind::EndRepairFillIn => write!(f, "end-repair-fill-in"),
            FilterKind::ATailing => write!(f, "a-tailing"),
        }
    }
}

/// How calls are scored and filtered.
#[derive(Clone, Debug, PartialEq)]
pub struct FilterOptions {
    /// The sample the BAM holds; required with several samples unless
    /// `pooled` is set.
    pub sample: Option<String>,
    /// Score every SNV against the whole BAM as one pooled sample, whatever
    /// the genotypes of the VCF's samples.
    pub pooled: bool,
    /// The filters to run.
    pub filters: Vec<FilterKind>,
    /// The model: its prior and the shape of its distance models.
    pub model: Model,
    /// The copied damage model.
    pub copied_damage: CopiedDamage,
    /// Apply `CopiedDamageArtifact` at or below this posterior.
    pub copied_damage_threshold: Option<f64>,
    /// The end repair fill-in model.
    pub end_repair_fill_in: EndRepairFillIn,
    /// Apply `EndRepairFillInArtifact` at or below this posterior.
    pub end_repair_fill_in_threshold: Option<f64>,
    /// The A-tailing model.
    pub a_tailing: ATailing,
    /// Apply `ATailingArtifact` at or below this posterior.
    pub a_tailing_threshold: Option<f64>,
}

impl Default for FilterOptions {
    fn default() -> Self {
        Self {
            sample: None,
            pooled: false,
            filters: FilterKind::ALL.to_vec(),
            model: Model::Chaff,
            copied_damage: CopiedDamage::default(),
            copied_damage_threshold: None,
            end_repair_fill_in: EndRepairFillIn::default(),
            end_repair_fill_in_threshold: None,
            a_tailing: ATailing::default(),
            a_tailing_threshold: None,
        }
    }
}

impl FilterOptions {
    fn enabled(&self, kind: FilterKind) -> bool {
        self.filters.contains(&kind)
    }

    fn prior_text(&self) -> &'static str {
        match self.model {
            Model::Chaff => "an artifact prior learned per sample and stratum",
            Model::Fgbio => "fgbio's (2 * maf)^2 mutation prior",
        }
    }

    /// Whether copied damage would score with a library's chance model: under
    /// the `chaff` model, when it runs.
    fn takes_chance(&self) -> bool {
        self.model == Model::Chaff && self.enabled(FilterKind::CopiedDamage)
    }

    /// Whether a call can be scored from its parent allele in place of REF:
    /// under the `chaff` model, when any filter runs.
    fn takes_parent(&self) -> bool {
        self.model == Model::Chaff && !self.filters.is_empty()
    }

    fn threshold_text(&self, kind: FilterKind) -> String {
        match kind.threshold(self) {
            Some(t) => format!("at or below a posterior of {t}"),
            None => "never applied without a threshold".to_string(),
        }
    }

    /// Add the INFO and FILTER lines of every enabled filter to a header, with
    /// the distances the filters scored with and whether any copied-damage
    /// call took its prior from the library's chance model.
    pub fn add_header_lines(&self, header: &mut vcf::Header, scales: &Scales, chance: bool) {
        let prior = self.prior_text();
        let copied_prior = if chance {
            "an artifact prior learned per sample and stratum, or, for a call with two or more alternate molecules in under 20% of its molecules, the share of the library's positions as deep with as many duplex changes that chance explains beyond noise, shrunk toward the share of the depths beside it"
        } else {
            prior
        };
        let decay = |kind: FilterKind, distance: Distance, scale: f64, end: &str| {
            let learned = match distance {
                Distance::Learned if scales.learned(kind) => ", learned from the calls,",
                Distance::Learned => ", the default without a call to learn it from,",
                Distance::Bases(_) => "",
            };
            format!("a {} bp decay{learned} from {end}", significant(scale, 3))
        };
        if self.takes_parent() {
            add_info(
                header,
                PARENT_INFO,
                Number::Unknown,
                Type::Character,
                &parent_description(),
            );
        }
        if self.enabled(FilterKind::CopiedDamage) {
            let classes: Vec<String> = self
                .copied_damage
                .classes
                .iter()
                .map(ToString::to_string)
                .collect();
            let distance = significant(scales.copied_damage, 3);
            let model = format!(
                "damage classes {} and {}",
                classes.join(","),
                decay(
                    FilterKind::CopiedDamage,
                    self.copied_damage.distance,
                    scales.copied_damage,
                    "the lesion strand's 5' end"
                ),
            );
            add_info(
                header,
                CopiedDamage::INFO_POSTERIOR,
                Number::Count(1),
                Type::Float,
                &format!("Posterior probability that the call is a real mutation rather than damage copied onto both strands, with {model} and {copied_prior}."),
            );
            add_info(
                header,
                CopiedDamage::INFO_RATIO,
                Number::Count(1),
                Type::Float,
                "Log10 likelihood ratio of copied damage to a real mutation.",
            );
            add_info(
                header,
                CopiedDamage::INFO_ALT,
                Number::Count(2),
                Type::Integer,
                &format!("Alternate molecules within {distance} bp of the lesion strand's 5' end, and all alternate molecules measured."),
            );
            add_info(
                header,
                CopiedDamage::INFO_REF,
                Number::Count(2),
                Type::Integer,
                &format!("Reference molecules within {distance} bp of the lesion strand's 5' end, and all reference molecules measured."),
            );
            if self.takes_parent() {
                add_info(
                    header,
                    WEIGHT_INFO,
                    Number::Count(1),
                    Type::Float,
                    "The weight in CDAP of the artifact hypothesis of the base other than REF in PA, where the sample carries REF and that base both: its molecules times its stratum's artifact odds over the two parents' such products; CDAC and CDRC count that base's hypothesis at or above 0.5 and REF's below.",
                );
            }
            add_filter(
                header,
                CopiedDamage::FILTER,
                &format!(
                    "Call is likely damage copied onto both strands, with {model}, {}.",
                    self.threshold_text(FilterKind::CopiedDamage)
                ),
            );
        }
        if self.enabled(FilterKind::ATailing) {
            let distance = self.a_tailing.distance;
            add_info(
                header,
                ATailing::INFO,
                Number::Count(1),
                Type::Float,
                &format!("Posterior probability that the call is a real mutation rather than an A-tailing artifact, with a {distance} bp window from the template end and {prior}."),
            );
            add_filter(
                header,
                ATailing::FILTER,
                &format!(
                    "Call is likely an A-tailing artifact, with a {distance} bp window from the template end, {}.",
                    self.threshold_text(FilterKind::ATailing)
                ),
            );
        }
        if self.enabled(FilterKind::EndRepairFillIn) {
            let model = match self.model {
                Model::Chaff => decay(
                    FilterKind::EndRepairFillIn,
                    self.end_repair_fill_in.distance,
                    scales.end_repair_fill_in,
                    "the 3' end of the strand each template was copied from, or the nearer end of a duplex consensus",
                ),
                Model::Fgbio => format!(
                    "a {} bp window from the nearest template end",
                    significant(scales.end_repair_fill_in, 3)
                ),
            };
            add_info(
                header,
                EndRepairFillIn::INFO,
                Number::Count(1),
                Type::Float,
                &format!("Posterior probability that the call is a real mutation rather than an end repair fill-in artifact, with {model} and {prior}."),
            );
            add_filter(
                header,
                EndRepairFillIn::FILTER,
                &format!(
                    "Call is likely an end repair fill-in artifact, with {model}, {}.",
                    self.threshold_text(FilterKind::EndRepairFillIn)
                ),
            );
        }
    }
}

/// The inputs and outputs of one run.
#[derive(Clone, Debug)]
pub struct FilterArgs {
    /// The somatic VCF or BCF, coordinate-sorted.
    pub input: PathBuf,
    /// The output VCF or BCF, or `-` for standard output.
    pub output: PathBuf,
    /// The coordinate-sorted BAM of the sample.
    pub bam: PathBuf,
    /// The indexed reference FASTA, needed by the copied damage filter.
    pub reference: Option<PathBuf>,
    /// The per-sample metrics TSV.
    pub metrics: Option<PathBuf>,
    /// The PDF of the sample's trinucleotide spectrum before and after
    /// filtering, which needs the reference FASTA.
    pub spectrum: Option<PathBuf>,
    /// The mapping and base quality floors.
    pub pileup: PileupOptions,
    /// The scoring and filtering options.
    pub options: FilterOptions,
}

/// A filter and one of its strata.
type Stratum = (FilterKind, String);

/// One filter's evidence for a call under one base the alternate may have
/// arisen from (see [`crate::parent`]).
#[derive(Clone, Debug, PartialEq)]
pub struct Hypothesis {
    /// The base the alternate arose from under this hypothesis.
    pub parent: u8,
    /// That base's molecules at the site, the hypothesis's share of the
    /// call's parents.
    pub molecules: u32,
    /// The stratum the filter scores the change in, or `None` when it scores
    /// no such change, so that this parent can only have given a mutation.
    pub stratum: Option<String>,
    /// The likelihood ratio and molecule counts.
    pub score: Score,
    /// The distances a decay scores the call by once its scale is known.
    pub distances: Option<Distances>,
    /// The artifact prior the posterior used, once known.
    pub prior: Option<f64>,
    /// The artifact prior the library's chance model gives, for copied damage
    /// in a profiled stratum, whichever prior the posterior used.
    pub chance_prior: Option<f64>,
    /// The hypothesis's weight among the call's parents, once known: its
    /// molecules times its prior odds over their sum.
    pub weight: Option<f64>,
}

/// One filter's score of one call.
#[derive(Clone, Debug, PartialEq)]
pub struct Annotation {
    /// The filter.
    pub kind: FilterKind,
    /// One hypothesis per base the alternate may have arisen from, REF's
    /// first where the sample carries REF; at least one holds a stratum.
    pub hypotheses: Vec<Hypothesis>,
    /// fgbio's per-call artifact prior.
    pub fgbio_prior: f64,
    /// The natural-log likelihood ratio, artifact to mutation, the posterior
    /// used, once known: the parents' combined (see [`combine`]).
    pub ratio: Option<f64>,
    /// The posterior probability of a true mutation, once known.
    pub posterior: Option<f64>,
    /// The call's molecules with a base at the quality floor, as a library
    /// profile counts a position's.
    pub depth: u32,
    /// Those whose base is the alternate allele, as a library profile counts
    /// a position's changes, whether or not the filter measures them.
    pub changes: u32,
    /// The bases the alternate may have arisen from where one is not REF,
    /// REF first where the sample carries it (see [`crate::parent`]).
    pub parents: Option<Vec<u8>>,
}

impl Annotation {
    /// The hypothesis the call is counted under: the one with a stratum and
    /// the greatest weight, or the first with a stratum while the weights are
    /// unknown.
    pub fn leading(&self) -> &Hypothesis {
        let mut leading: Option<&Hypothesis> = None;
        for hypothesis in self.hypotheses.iter().filter(|h| h.stratum.is_some()) {
            let heavier = match leading {
                None => true,
                Some(l) => hypothesis.weight.unwrap_or(0.0) > l.weight.unwrap_or(0.0),
            };
            if heavier {
                leading = Some(hypothesis);
            }
        }
        leading.expect("an annotation holds a hypothesis with a stratum")
    }

    /// The stratum the call is counted in.
    pub fn stratum(&self) -> &str {
        self.leading()
            .stratum
            .as_deref()
            .expect("the leading hypothesis has a stratum")
    }

    /// The likelihood ratio and molecule counts of the leading hypothesis.
    pub fn score(&self) -> &Score {
        &self.leading().score
    }

    /// Whether the call teaches its filter's priors and scales: a call with
    /// one parent does, and one with two, whose stratum is uncertain, does
    /// not.
    pub fn teaches(&self) -> bool {
        self.hypotheses.len() == 1
    }

    /// The weight of the base other than REF, where the sample carries both.
    pub fn other_weight(&self) -> Option<f64> {
        match self.hypotheses.as_slice() {
            [_, other] => other.weight,
            _ => None,
        }
    }
}

/// The sample label of a pooled run in the metrics, the spectrum, and the log.
pub const POOLED_SAMPLE: &str = "pooled";

/// The index and label of the sample under test, resolved as fgbio does: the
/// named sample, or the only sample when none is named. A pooled run, or a
/// VCF/BCF without samples, has no index and the label [`POOLED_SAMPLE`].
pub fn resolve_sample(
    header: &vcf::Header,
    sample: Option<&str>,
    pooled: bool,
) -> Result<(Option<usize>, String)> {
    let names = header.sample_names();
    match (sample, pooled) {
        (Some(_), true) => bail!("--sample and --pooled cannot be used together"),
        (None, true) => Ok((None, POOLED_SAMPLE.to_string())),
        (Some(name), false) => match names.get_index_of(name) {
            Some(i) => Ok((Some(i), name.to_string())),
            None => {
                bail!("there is no genotype with the following sample in the input VCF/BCF: {name}")
            }
        },
        (None, false) => match names.len() {
            1 => Ok((Some(0), names[0].clone())),
            0 => Ok((None, POOLED_SAMPLE.to_string())),
            n => bail!(
                "the input VCF/BCF has {n} samples, so --sample must name the one the BAM holds, or --pooled must score every call against the whole BAM"
            ),
        },
    }
}

/// The description of the parent alleles INFO.
fn parent_description() -> String {
    format!(
        "The bases the alternate allele may have arisen from, written where one is a base other than REF and the called alternates on {MIN_PARENT_MOLECULES} or more molecules: that base alone where REF holds at most {share}% of the molecules that hold no called alternate, or at most {MAX_STRAY_MOLECULES} of them, which the filters count as the reference molecules and class the call from; or REF then that base where each holds more, when each filter scores the call under both and weighs each parent's artifact hypothesis by its molecules times its stratum's artifact odds.",
        share = (100.0 * MIN_ALLELE_SHARE).round()
    )
}

/// Refuse a header that already declares an INFO or FILTER of an enabled
/// filter, from an earlier run of chaff or fgbio, whose values would otherwise
/// sit under this run's descriptions, or a parent alleles INFO defined other
/// than this run would define it.
fn refuse_earlier_annotations(header: &vcf::Header, options: &FilterOptions) -> Result<()> {
    let mut found = Vec::new();
    if let Some(info) = header.infos().get(PARENT_INFO) {
        let ours = (Number::Unknown, Type::Character, parent_description());
        if options.takes_parent()
            && (info.number(), info.ty(), info.description().to_string()) != ours
        {
            found.push(format!("INFO/{PARENT_INFO}"));
        }
    }
    for kind in options.filters.iter() {
        for id in kind.info_ids() {
            if header.infos().contains_key(*id) {
                found.push(format!("INFO/{id}"));
            }
        }
        if header.filters().contains_key(kind.filter_id()) {
            found.push(format!("FILTER/{}", kind.filter_id()));
        }
    }
    if !found.is_empty() {
        bail!(
            "the input VCF/BCF already has {}, from an earlier run; remove them first, e.g. with bcftools annotate -x {}",
            found.join(", ").replace('/', " "),
            found.join(",")
        );
    }
    Ok(())
}

/// Rejects records that step backwards in coordinate order.
struct CoordinateOrder {
    ranks: HashMap<String, usize>,
    last: Option<(usize, usize, String)>,
}

impl CoordinateOrder {
    fn new(header: &vcf::Header) -> Self {
        let ranks = header
            .contigs()
            .keys()
            .enumerate()
            .map(|(i, name)| (name.clone(), i))
            .collect();
        Self { ranks, last: None }
    }

    fn check(&mut self, contig: &str, pos: usize) -> Result<()> {
        let next_rank = self.ranks.len();
        let rank = *self.ranks.entry(contig.to_string()).or_insert(next_rank);
        if let Some((last_rank, last_pos, last_contig)) = &self.last {
            if (rank, pos) < (*last_rank, *last_pos) {
                bail!("the input VCF/BCF is not coordinate sorted: {contig}:{pos} follows {last_contig}:{last_pos}");
            }
        }
        self.last = Some((rank, pos, contig.to_string()));
        Ok(())
    }
}

/// The upper-cased REF and first alternate base of a heterozygous call whose
/// every called allele is one base: an SNV the filters can score.
fn snv(gt: &Genotype) -> Option<(u8, u8)> {
    if !(gt.is_het() && gt.calls_are_single_bases()) {
        return None;
    }
    let ref_base = gt.reference().bytes().next()?;
    let alt_base = gt.first_alt()?.bytes().next()?;
    Some((ref_base.to_ascii_uppercase(), alt_base.to_ascii_uppercase()))
}

/// The reference bases before, at, and after an SNV, refusing a REF that
/// disagrees with the FASTA.
fn snv_context(
    reference: &mut Reference,
    gt: &Genotype,
    contig: &str,
    pos: usize,
    ref_base: u8,
) -> Result<(Option<u8>, u8, Option<u8>)> {
    let context = reference.context(contig, pos)?;
    if context.1 != ref_base {
        bail!(
            "the call at {contig}:{pos} has REF {}, but the reference FASTA has {} there",
            gt.reference(),
            context.1 as char
        );
    }
    Ok(context)
}

/// Score one call, with its reference context when known, under every enabled
/// filter that applies to it and every base its alternate may have arisen
/// from, returning the annotations and those parents. With `spectrum` set the
/// parents are found even for a call no filter scores, so its channel does
/// not depend on which filters run.
#[allow(clippy::too_many_arguments)]
fn score_call(
    gt: &Genotype,
    contig: &str,
    pos: usize,
    options: &FilterOptions,
    evidence: &mut dyn Evidence,
    context: Option<(Option<u8>, u8, Option<u8>)>,
    cache: &mut Option<((String, usize), Vec<Molecule>)>,
    spectrum: bool,
) -> Result<(Vec<Annotation>, Option<Parents>)> {
    let kinds: Vec<FilterKind> = FilterKind::ALL
        .into_iter()
        .filter(|k| options.enabled(*k) && k.applies_to(gt))
        .collect();
    let (Some(ref_allele), Some(alt_allele)) = (gt.reference().bytes().next(), gt.first_alt())
    else {
        return Ok((Vec::new(), None));
    };
    let Some(alt_allele) = alt_allele.bytes().next() else {
        return Ok((Vec::new(), None));
    };
    if kinds.is_empty() && !(spectrum && options.takes_parent() && gt.calls_are_single_bases()) {
        return Ok((Vec::new(), None));
    }
    let (ref_base, alt_base) = (
        ref_allele.to_ascii_uppercase(),
        alt_allele.to_ascii_uppercase(),
    );
    let key = (contig.to_string(), pos);
    if cache.as_ref().map(|(k, _)| k) != Some(&key) {
        let position = Position::try_from(pos).context("a VCF position must be at least 1")?;
        let molecules = evidence
            .molecules(contig, position)
            .with_context(|| format!("failed to read molecules at {contig}:{pos}"))?;
        *cache = Some((key, molecules));
    }
    let molecules = &cache.as_ref().expect("filled above").1;
    let count = |base: u8| molecules.iter().filter(|m| m.base == base).count() as u32;
    let parents = if options.takes_parent() {
        let alts: Vec<u8> = gt
            .alts()
            .filter_map(|alt| alt.bytes().next())
            .map(|base| base.to_ascii_uppercase())
            .collect();
        parents(molecules, ref_base, &alts)
    } else {
        Parents::Reference(Parent {
            base: ref_base,
            molecules: count(ref_base),
        })
    };
    if kinds.is_empty() {
        return Ok((Vec::new(), Some(parents)));
    }
    let depth = molecules
        .iter()
        .filter(|m| matches!(m.base, b'A' | b'C' | b'G' | b'T'))
        .count() as u32;
    let fgbio_prior = fgbio_artifact_prior(
        count(alt_base),
        parents.first().molecules,
        molecules.len() as u32,
    );

    let hypothesis = |kind: FilterKind, parent: Parent| {
        let base = parent.base;
        let substitution = sbs6(base, alt_base).unwrap_or_else(|| "other".to_string());
        let scored = match kind {
            FilterKind::EndRepairFillIn => {
                let filter = &options.end_repair_fill_in;
                Some(match options.model {
                    Model::Chaff => (
                        substitution,
                        Score::default(),
                        Some(filter.distances(molecules, base, alt_base)),
                    ),
                    Model::Fgbio => (substitution, filter.score(molecules, base, alt_base), None),
                })
            }
            FilterKind::ATailing => {
                let mut score = options.a_tailing.score(molecules, base, alt_base);
                if options.model == Model::Chaff && score.alt_molecules == 0 {
                    score.log_likelihood_ratio = None;
                }
                Some((substitution, score, None))
            }
            FilterKind::CopiedDamage => {
                match (options.copied_damage.classify(base, alt_base), context) {
                    (Some((class, strand)), Some((prev, _, next))) => {
                        let damage = DamageSite {
                            class,
                            strand,
                            context: Context::of(prev, base, next),
                        };
                        let distances = options
                            .copied_damage
                            .distances(molecules, base, alt_base, strand);
                        Some((damage.stratum(), Score::default(), Some(distances)))
                    }
                    _ => None,
                }
            }
        };
        let (stratum, score, distances) = match scored {
            Some((stratum, score, distances)) => (Some(stratum), score, distances),
            None => (None, Score::default(), None),
        };
        Hypothesis {
            parent: base,
            molecules: parent.molecules,
            stratum,
            score,
            distances,
            prior: None,
            chance_prior: None,
            weight: None,
        }
    };
    let mut annotations = Vec::with_capacity(kinds.len());
    for kind in kinds {
        let hypotheses: Vec<Hypothesis> = parents
            .each()
            .map(|parent| hypothesis(kind, parent))
            .collect();
        if hypotheses.iter().any(|h| h.stratum.is_some()) {
            annotations.push(Annotation {
                kind,
                hypotheses,
                fgbio_prior,
                ratio: None,
                posterior: None,
                depth,
                changes: count(alt_base),
                parents: parents.bases(),
            });
        }
    }
    Ok((annotations, Some(parents)))
}

/// The distance each filter scored with, in bases: a decay's scale, learned
/// or fixed, or a window.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Scales {
    /// The copied damage decay's scale.
    pub copied_damage: f64,
    /// The end repair fill-in decay's scale under the `chaff` model, or its
    /// window under `fgbio`.
    pub end_repair_fill_in: f64,
    /// The A-tailing window.
    pub a_tailing: f64,
    /// Whether the copied damage scale was learned from calls, rather than
    /// fixed or left at the default for want of calls.
    pub copied_damage_learned: bool,
    /// Whether the end repair fill-in scale was learned from calls.
    pub end_repair_fill_in_learned: bool,
}

impl Scales {
    /// Whether `kind`'s scale was learned from calls.
    pub fn learned(&self, kind: FilterKind) -> bool {
        match kind {
            FilterKind::CopiedDamage => self.copied_damage_learned,
            FilterKind::EndRepairFillIn => self.end_repair_fill_in_learned,
            FilterKind::ATailing => false,
        }
    }

    /// The distance `kind` scored with.
    pub fn of(&self, kind: FilterKind) -> f64 {
        match kind {
            FilterKind::CopiedDamage => self.copied_damage,
            FilterKind::EndRepairFillIn => self.end_repair_fill_in,
            FilterKind::ATailing => self.a_tailing,
        }
    }
}

/// Learn or fix each decay's scale from all of its filter's calls, and score
/// every call the decay holds distances for at that scale, each call's
/// reference distances shrunk toward its stratum's pooled ones.
fn score_decays(calls: &mut [Vec<Annotation>], options: &FilterOptions) -> Scales {
    let mut scales = Scales {
        copied_damage: options
            .copied_damage
            .distance
            .bases(CopiedDamage::FALLBACK_SCALE),
        end_repair_fill_in: options.end_repair_fill_in.window(),
        a_tailing: f64::from(options.a_tailing.distance),
        copied_damage_learned: false,
        end_repair_fill_in_learned: false,
    };
    let decays = [
        (FilterKind::CopiedDamage, options.copied_damage.distance),
        (
            FilterKind::EndRepairFillIn,
            options.end_repair_fill_in.distance,
        ),
    ];
    for (kind, distance) in decays {
        let mut pools: BTreeMap<String, ReferencePool> = BTreeMap::new();
        let mut held: Vec<(&Distances, &str)> = Vec::new();
        let mut scoring = false;
        for annotation in calls.iter().flatten().filter(|a| a.kind == kind) {
            for hypothesis in &annotation.hypotheses {
                let (Some(stratum), Some(distances)) = (&hypothesis.stratum, &hypothesis.distances)
                else {
                    continue;
                };
                scoring = true;
                if annotation.teaches() {
                    pools
                        .entry(stratum.clone())
                        .or_default()
                        .add(&distances.reference, &distances.spans);
                    held.push((distances, stratum));
                }
            }
        }
        if !scoring {
            continue;
        }
        let duplex = kind == FilterKind::EndRepairFillIn
            && 2 * held.iter().filter(|(d, _)| d.duplex).count() > held.len();
        let fallback = match kind {
            FilterKind::CopiedDamage => CopiedDamage::FALLBACK_SCALE,
            _ => EndRepairFillIn::fallback_scale(duplex),
        };
        let weights = |scale: f64| -> BTreeMap<&str, f64> {
            pools
                .iter()
                .filter_map(|(stratum, pool)| Some((stratum.as_str(), pool.ln_mean_weight(scale)?)))
                .collect()
        };
        let ratios = |scale: f64| -> Vec<f64> {
            let weights = weights(scale);
            held.iter()
                .filter_map(|(d, stratum)| {
                    d.scale_fit_log_likelihood_ratio(scale, weights.get(stratum).copied())
                })
                .collect()
        };
        let teaching = ratios(fallback).len();
        let scale = match distance {
            Distance::Bases(bases) => bases,
            Distance::Learned if teaching == 0 => fallback,
            Distance::Learned => learn_scale(ratios, fallback),
        };
        match kind {
            FilterKind::CopiedDamage => scales.copied_damage = scale,
            _ => scales.end_repair_fill_in = scale,
        }
        if distance == Distance::Learned && teaching > 0 {
            match kind {
                FilterKind::CopiedDamage => scales.copied_damage_learned = true,
                _ => scales.end_repair_fill_in_learned = true,
            }
            let of = if duplex { " of a duplex consensus" } else { "" };
            info!(
                "{kind}: learned a decay scale of {scale:.2} bp from {}{of}",
                plural(teaching, "call")
            );
        }
        let weights = weights(scale);
        for annotation in calls.iter_mut().flatten().filter(|a| a.kind == kind) {
            for hypothesis in annotation.hypotheses.iter_mut() {
                if let Some(distances) = hypothesis.distances.take() {
                    let pool = hypothesis
                        .stratum
                        .as_deref()
                        .and_then(|stratum| weights.get(stratum).copied());
                    hypothesis.score = distances.score(scale, pool);
                }
            }
        }
    }
    scales
}

/// The learned artifact fractions of each filter and each of its strata,
/// and the calls whose prior came from a library's chance model.
#[derive(Clone, Debug, Default, PartialEq)]
struct Fractions {
    filters: BTreeMap<FilterKind, f64>,
    strata: BTreeMap<Stratum, f64>,
    chance_calls: usize,
}

/// Learn the priors and fill in every annotation's posterior, returning the
/// learned artifact fractions. Under the `chaff` model, copied damage with
/// at least [`MIN_CHANCE_CHANGES`] alternate molecules, fewer than a
/// germline share of its molecules, takes each call's prior from its
/// stratum's chance model in `chances`, unless `prior` asks for the learned
/// one: the share chance explains at the call's depth (see
/// [`Chance::prior`]), with the stratum's learned fraction as its last
/// fallback.
fn assign_posteriors(
    calls: &mut [Vec<Annotation>],
    model: Model,
    prior: CopiedDamagePrior,
    chances: &BTreeMap<String, Chance>,
) -> Fractions {
    let mut filters: BTreeMap<FilterKind, Vec<f64>> = BTreeMap::new();
    let mut strata: BTreeMap<Stratum, Vec<f64>> = BTreeMap::new();
    for annotation in calls.iter().flatten().filter(|a| a.teaches()) {
        for hypothesis in &annotation.hypotheses {
            if let (Some(stratum), Some(llr)) =
                (&hypothesis.stratum, hypothesis.score.log_likelihood_ratio)
            {
                filters.entry(annotation.kind).or_default().push(llr);
                strata
                    .entry((annotation.kind, stratum.clone()))
                    .or_default()
                    .push(llr);
            }
        }
    }
    let filters: BTreeMap<FilterKind, f64> = filters
        .into_iter()
        .map(|(kind, llrs)| (kind, learn_artifact_fraction(&llrs, FILTER_PRIOR)))
        .collect();
    let strata = strata
        .into_iter()
        .map(|(key, llrs)| {
            let prior = BetaPrior {
                mean: filters[&key.0],
                strength: STRATUM_PRIOR_STRENGTH,
            };
            (key, learn_artifact_fraction(&llrs, prior))
        })
        .collect();
    let mut fractions = Fractions {
        filters,
        strata,
        chance_calls: 0,
    };
    for annotation in calls.iter_mut().flatten() {
        let (kind, depth, changes) = (annotation.kind, annotation.depth, annotation.changes);
        let fgbio_prior = annotation.fgbio_prior;
        let beyond_chance = changes < MIN_CHANCE_CHANGES || germline(changes, depth);
        let in_play =
            |h: &Hypothesis| h.stratum.is_none() || h.score.log_likelihood_ratio.is_some();
        let total: f64 = annotation
            .hypotheses
            .iter()
            .filter(|h| in_play(h))
            .map(|h| f64::from(h.molecules))
            .sum();
        let parents = annotation.hypotheses.iter().filter(|h| in_play(h)).count() as f64;
        let mut took_chance = false;
        let mut weighed = Vec::with_capacity(annotation.hypotheses.len());
        for hypothesis in annotation.hypotheses.iter_mut() {
            let share = if !in_play(hypothesis) {
                0.0
            } else if total > 0.0 {
                f64::from(hypothesis.molecules) / total
            } else {
                1.0 / parents
            };
            let unscored = Weighed {
                share,
                prior: 0.0,
                ratio: None,
            };
            let (Some(stratum), Some(llr)) = (
                hypothesis.stratum.as_deref(),
                hypothesis.score.log_likelihood_ratio,
            ) else {
                weighed.push(unscored);
                continue;
            };
            let learned = fractions.prior(kind, stratum);
            let chance = chances
                .get(stratum)
                .filter(|_| model == Model::Chaff && kind == FilterKind::CopiedDamage);
            hypothesis.chance_prior = chance.map(|chance| {
                if beyond_chance {
                    return learned;
                }
                chance.prior(depth, changes, learned)
            });
            let artifact_prior = match (model, prior, hypothesis.chance_prior) {
                (Model::Fgbio, _, _) => fgbio_prior,
                (Model::Chaff, CopiedDamagePrior::Chance, Some(chance)) if !beyond_chance => {
                    took_chance = true;
                    chance
                }
                (Model::Chaff, _, _) => learned,
            };
            hypothesis.prior = Some(artifact_prior);
            weighed.push(Weighed {
                share,
                prior: artifact_prior,
                ratio: Some(llr),
            });
        }
        let Some(combined) = combine(&weighed) else {
            continue;
        };
        for (hypothesis, weight) in annotation.hypotheses.iter_mut().zip(combined.weights) {
            hypothesis.weight = Some(weight);
        }
        annotation.ratio = Some(combined.ratio);
        annotation.posterior = Some(posterior_mutation(combined.ratio, combined.prior));
        if took_chance {
            fractions.chance_calls += 1;
        }
    }
    fractions
}

impl Fractions {
    /// The learned artifact fraction of a stratum, or of its filter where no
    /// call taught the stratum, or the filter prior's mean where none taught
    /// the filter.
    fn prior(&self, kind: FilterKind, stratum: &str) -> f64 {
        self.strata
            .get(&(kind, stratum.to_string()))
            .or_else(|| self.filters.get(&kind))
            .copied()
            .unwrap_or(FILTER_PRIOR.mean)
    }
}

/// Write one call's annotations into its record.
fn annotate_record(record: &mut RecordBuf, annotations: &[Annotation], options: &FilterOptions) {
    let mut new_filters = Vec::new();
    if !annotations.is_empty() {
        record.info_mut().as_mut().shift_remove(PARENT_INFO);
    }
    if let Some(bases) = annotations.iter().find_map(|a| a.parents.as_ref()) {
        let bases = bases.iter().map(|&base| Some(base as char)).collect();
        record.info_mut().insert(
            PARENT_INFO.to_string(),
            Some(Value::Array(Array::Character(bases))),
        );
    }
    for annotation in annotations {
        let (kind, score) = (annotation.kind, annotation.score());
        let info = record.info_mut();
        if let (Some(posterior), Some(ratio)) = (annotation.posterior, annotation.ratio) {
            info.insert(
                kind.posterior_id().to_string(),
                Some(Value::Float(vcf_float(posterior))),
            );
            if kind == FilterKind::CopiedDamage {
                info.insert(
                    CopiedDamage::INFO_RATIO.to_string(),
                    Some(Value::Float(CopiedDamage::log10_ratio(ratio))),
                );
            }
            if is_filtered(posterior, kind.threshold(options)) {
                new_filters.push(kind.filter_id().to_string());
            }
        }
        if kind == FilterKind::CopiedDamage {
            let pair = |a: u32, b: u32| {
                Some(Value::Array(Array::Integer(vec![
                    Some(a as i32),
                    Some(b as i32),
                ])))
            };
            info.insert(
                CopiedDamage::INFO_ALT.to_string(),
                pair(score.alt_congruent, score.alt_molecules),
            );
            info.insert(
                CopiedDamage::INFO_REF.to_string(),
                pair(score.ref_congruent, score.ref_molecules),
            );
            if let Some(weight) = annotation.other_weight() {
                info.insert(
                    WEIGHT_INFO.to_string(),
                    Some(Value::Float(vcf_float(weight))),
                );
            }
        }
    }
    if new_filters.is_empty() {
        return;
    }
    let filters = record.filters_mut();
    if filters.is_pass() {
        *filters = Filters::default();
    }
    filters.as_mut().extend(new_filters);
}

/// Score, annotate, and filter the calls of `input` into `output` with
/// molecules from `evidence`, returning the per-stratum metrics.
pub fn filter_vcf(
    input: &Path,
    output: &Path,
    evidence: &mut dyn Evidence,
    reference: Option<&mut Reference>,
    options: &FilterOptions,
) -> Result<Vec<StratumMetrics>> {
    let report = filter_vcf_report(input, output, evidence, reference, options, false, true)?;
    Ok(report.metrics)
}

/// What one run reports about the sample it filtered.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// The sample under test.
    pub sample: String,
    /// One row per filter and stratum.
    pub metrics: Vec<StratumMetrics>,
    /// The trinucleotide spectrum of the scored SNVs, when asked for.
    pub spectrum: Option<Spectrum>,
}

/// As [`filter_vcf`], also tallying the sample's trinucleotide spectrum when
/// `spectrum` is set, which needs the reference. Copied damage under the
/// `chaff` model waits for the library's profile only when it scored a call,
/// for its priors, or when `metrics` asks for the library's rates.
pub fn filter_vcf_report(
    input: &Path,
    output: &Path,
    evidence: &mut dyn Evidence,
    mut reference: Option<&mut Reference>,
    options: &FilterOptions,
    spectrum: bool,
    metrics: bool,
) -> Result<Report> {
    if options.enabled(FilterKind::CopiedDamage) && reference.is_none() {
        bail!("the copied damage filter needs a reference FASTA (--ref)");
    }
    if spectrum && reference.is_none() {
        bail!("the spectrum needs a reference FASTA (--ref)");
    }
    if options.filters.is_empty() {
        log::warn!("every filter is disabled, so chaff will copy the input unchanged");
    }

    let mut reader = VariantReader::open(input)?;
    let header = reader
        .read_header()
        .context("failed to read the VCF/BCF header")?;
    let (sample_index, sample) =
        resolve_sample(&header, options.sample.as_deref(), options.pooled)?;
    if sample_index.is_none() {
        let why = if options.pooled {
            "--pooled is set"
        } else {
            "the input VCF/BCF has no samples"
        };
        info!("scoring every SNV against the whole BAM as one sample, {sample}, heterozygous for REF and its first alternate allele, since {why}");
    }
    refuse_earlier_annotations(&header, options)?;
    let mut order = CoordinateOrder::new(&header);
    let mut cache = None;
    let mut calls: Vec<Vec<Annotation>> = Vec::new();
    let mut channels: Vec<Option<usize>> = Vec::new();
    let mut skipped: BTreeMap<Skip, u64> = BTreeMap::new();
    let mut record = RecordBuf::default();
    while reader.read_record(&header, &mut record)? != 0 {
        let contig = record.reference_sequence_name().to_string();
        let pos = record.variant_start().map(usize::from).unwrap_or(0);
        order.check(&contig, pos)?;
        let gt = match Genotype::scored(&record, sample_index) {
            Ok(gt) if pos > 0 => gt,
            scored => {
                *skipped
                    .entry(scored.err().unwrap_or(Skip::NotSnv))
                    .or_default() += 1;
                calls.push(Vec::new());
                channels.push(None);
                continue;
            }
        };
        let bases = snv(&gt);
        let context = match (bases, reference.as_deref_mut()) {
            (Some((ref_base, _)), Some(reference)) => {
                Some(snv_context(reference, &gt, &contig, pos, ref_base)?)
            }
            _ => None,
        };
        let (annotations, parents) = score_call(
            &gt, &contig, pos, options, evidence, context, &mut cache, spectrum,
        )?;
        let in_place = parents.and_then(|p| p.in_place_of_reference());
        channels.push(
            bases
                .zip(context)
                .and_then(|((_, alt_base), (prev, base, next))| {
                    channel(prev, in_place.unwrap_or(base), alt_base, next)
                }),
        );
        if annotations.is_empty() {
            *skipped.entry(Skip::NoFilter).or_default() += 1;
        }
        calls.push(annotations);
    }
    log_scored(&sample, &calls, &skipped);
    let spanning = evidence.spanning_molecules();
    if spanning > 0 {
        info!("{spanning} molecules at the scored sites were unpaired duplex consensus, as CODEC's are, measured from both ends of their one record");
    }

    let scales = score_decays(&mut calls, options);
    let damaged = calls
        .iter()
        .flatten()
        .any(|a| a.kind == FilterKind::CopiedDamage);
    let library = if options.takes_chance() && (damaged || metrics) {
        evidence.library()?
    } else {
        None
    };
    let chances: BTreeMap<String, Chance> = library
        .iter()
        .flat_map(|library| &library.strata)
        .map(|(stratum, profile)| (stratum.clone(), profile.chance()))
        .collect();
    log_chance(&chances);
    let prior = options.copied_damage.prior;
    let fractions = assign_posteriors(&mut calls, options.model, prior, &chances);
    match (library.is_some(), prior) {
        (true, CopiedDamagePrior::Chance) => info!(
            "{} took a copied-damage prior from the library's chance model",
            plural(fractions.chance_calls, "call")
        ),
        (true, CopiedDamagePrior::Learned) => info!(
            "copied damage keeps the priors learned from the calls, as --copied-damage-prior learned asks, and the library's chance model fills only the metrics"
        ),
        (false, _) => {}
    }

    let mut out_header = header.clone();
    options.add_header_lines(&mut out_header, &scales, fractions.chance_calls > 0);
    let mut writer = VariantWriter::create(output)?;
    writer.write_header(&out_header)?;
    let mut reader = VariantReader::open(input)?;
    let _ = reader.read_header()?;
    let mut index = 0;
    while reader.read_record(&header, &mut record)? != 0 {
        let annotations = calls
            .get(index)
            .context("the input VCF/BCF changed while it was read")?;
        annotate_record(&mut record, annotations, options);
        writer.write_record(&out_header, &record)?;
        index += 1;
    }
    writer.finish()?;

    let rows = metrics_rows(
        &sample,
        &calls,
        &fractions,
        &scales,
        options,
        library.as_ref(),
        &chances,
    );
    for row in rows.iter().filter(|row| row.calls > 0) {
        info!(
            "{} {}: {}, artifact fraction {}, {} filtered, {} of {} congruent",
            row.filter,
            row.stratum,
            plural(row.calls as usize, "call"),
            row.artifact_fraction
                .map_or_else(|| "per call".to_string(), |f| format!("{f:.4}")),
            row.filtered,
            row.alt_congruent,
            plural(row.alt_molecules as usize, "alternate molecule"),
        );
    }
    let spectrum = spectrum.then(|| tally_spectrum(&calls, &channels, options));
    Ok(Report {
        sample,
        metrics: rows,
        spectrum,
    })
}

/// Log how many of a sample's calls were scored, and why the others were
/// not, warning when none was.
fn log_scored(sample: &str, calls: &[Vec<Annotation>], skipped: &BTreeMap<Skip, u64>) {
    let scored = calls.iter().filter(|a| !a.is_empty()).count();
    info!(
        "scored {} of {} of sample {sample}",
        scored,
        plural(calls.len(), "call")
    );
    for (skip, count) in skipped {
        info!(
            "skipped {}: {}",
            plural(*count as usize, "call"),
            skip.reason()
        );
    }
    let parented = |both: bool| {
        calls
            .iter()
            .filter(|call| {
                call.first()
                    .is_some_and(|a| a.parents.is_some() && a.teaches() != both)
            })
            .count()
    };
    let (in_place, beside) = (parented(false), parented(true));
    if in_place > 0 {
        info!(
            "scored {} from the base the sample carries in place of REF ({PARENT_INFO})",
            plural(in_place, "call")
        );
    }
    if beside > 0 {
        info!(
            "scored {} from REF and another base the sample carries ({PARENT_INFO}), each parent weighed by its molecules and its stratum's artifact odds",
            plural(beside, "call")
        );
    }
    if scored == 0 {
        log::warn!(
            "no call of sample {sample} was scored: the filters score heterozygous SNVs, and SNVs without a genotype"
        );
    }
}

/// A count and a noun, the noun plural unless the count is one.
pub(crate) fn plural(count: usize, noun: &str) -> String {
    match count {
        1 => format!("1 {noun}"),
        n => format!("{n} {noun}s"),
    }
}

/// The trinucleotide spectrum of the calls with a channel: every one before
/// filtering, each weighed by the product of its posteriors, a call without
/// one weighing one, and, when any enabled filter has a threshold, the ones no
/// filter flagged.
fn tally_spectrum(
    calls: &[Vec<Annotation>],
    channels: &[Option<usize>],
    options: &FilterOptions,
) -> Spectrum {
    let thresholded = options
        .filters
        .iter()
        .any(|k| k.threshold(options).is_some());
    let mut spectrum = Spectrum::new(thresholded);
    for (annotations, channel) in calls.iter().zip(channels) {
        let Some(channel) = *channel else {
            continue;
        };
        let posteriors = annotations
            .iter()
            .filter_map(|a| a.posterior.map(|p| (a.kind, p)));
        let flagged = posteriors
            .clone()
            .any(|(kind, p)| is_filtered(p, kind.threshold(options)));
        let weight = posteriors.map(|(_, p)| p).product();
        spectrum.add(channel, flagged, weight);
    }
    spectrum
}

/// Log each stratum's chance model: how much of the library's positions
/// with one to three changes chance explains.
fn log_chance(chances: &BTreeMap<String, Chance>) {
    for (stratum, chance) in chances {
        let shown: Vec<String> = (1..=3)
            .map(|k| {
                let (expected, observed) = chance.at(k);
                format!("{expected:.1} of {observed} with {k}")
            })
            .collect();
        info!(
            "copied-damage {stratum}: {:.3e} changes per molecule by chance, dispersion {:.3} (single strand {:.3}); chance explains {} change(s)",
            chance.rate,
            chance.dispersion,
            chance.fitted,
            shown.join(", ")
        );
        if !chance.fits() {
            log::warn!(
                "copied-damage {stratum}: chance expects more positions with two or more changes than were observed, by {:.1}% of them, even varying no more than a Poisson",
                100.0 * chance.excess
            );
        }
    }
}

/// Pool every annotation into one metrics row per filter and stratum, with a
/// row for each stratum of an enabled filter that holds no call.
fn metrics_rows(
    sample: &str,
    calls: &[Vec<Annotation>],
    fractions: &Fractions,
    scales: &Scales,
    options: &FilterOptions,
    library: Option<&LibraryProfile>,
    chances: &BTreeMap<String, Chance>,
) -> Vec<StratumMetrics> {
    let learned = options.model == Model::Chaff;
    let scored: BTreeSet<FilterKind> = calls.iter().flatten().map(|a| a.kind).collect();
    let learns_distance = |kind: FilterKind| match kind {
        FilterKind::CopiedDamage => options.copied_damage.distance == Distance::Learned,
        FilterKind::EndRepairFillIn => {
            learned && options.end_repair_fill_in.distance == Distance::Learned
        }
        FilterKind::ATailing => false,
    };
    let empty = |key: &Stratum| {
        let (kind, stratum) = key;
        let row = StratumMetrics {
            sample: sample.to_string(),
            filter: kind.to_string(),
            stratum: stratum.clone(),
            artifact_fraction: learned
                .then(|| fractions.strata.get(key).copied())
                .flatten(),
            filter_artifact_fraction: learned
                .then(|| fractions.filters.get(kind).copied())
                .flatten(),
            distance: (scored.contains(kind) || !learns_distance(*kind)).then(|| scales.of(*kind)),
            ..StratumMetrics::default()
        };
        let row = match (kind, library.and_then(|l| l.stratum(stratum))) {
            (FilterKind::CopiedDamage, Some(profile)) => StratumMetrics {
                change_rate: profile.change_rate(),
                single_strand_rate: profile.single_strand_rate(),
                conversion_ratio: profile.conversion_ratio(),
                chance_excess: chances.get(stratum).map(|c| c.excess),
                ..row
            },
            _ => row,
        };
        (row, Vec::new())
    };
    let mut rows: BTreeMap<Stratum, (StratumMetrics, Vec<(u32, f64)>)> = options
        .filters
        .iter()
        .flat_map(|&kind| kind.strata(options).into_iter().map(move |s| (kind, s)))
        .map(|key| {
            let row = empty(&key);
            (key, row)
        })
        .collect();
    let mut priors: BTreeMap<Stratum, (f64, u64)> = BTreeMap::new();
    for annotation in calls.iter().flatten() {
        let key = (annotation.kind, annotation.stratum().to_string());
        let (row, trials) = rows.entry(key.clone()).or_insert_with(|| empty(&key));
        row.calls += 1;
        let score = annotation.score();
        row.alt_molecules += u64::from(score.alt_molecules);
        row.alt_congruent += u64::from(score.alt_congruent);
        row.ref_molecules += u64::from(score.ref_molecules);
        row.ref_congruent += u64::from(score.ref_congruent);
        if score.alt_molecules > 0 {
            let null = null_fraction(score.ref_congruent, score.ref_molecules);
            trials.push((score.alt_molecules, null));
        }
        match annotation.posterior {
            Some(posterior) => {
                row.expected_artifacts += 1.0 - posterior;
                row.expected_mutations += posterior;
                if is_filtered(posterior, annotation.kind.threshold(options)) {
                    row.filtered += 1;
                }
            }
            None => row.expected_mutations += 1.0,
        }
        if let Some(prior) = annotation.leading().chance_prior {
            let (sum, calls) = priors.entry(key).or_default();
            *sum += prior;
            *calls += 1;
        }
    }
    rows.into_iter()
        .map(|(key, (row, trials))| {
            let chance_fraction = priors.get(&key).map(|(sum, calls)| sum / *calls as f64);
            StratumMetrics {
                chance_fraction,
                ..row
            }
            .finish(&trials)
        })
        .collect()
}

/// Filter the calls with molecules from `evidence`, writing the metrics and
/// the spectrum when asked.
pub fn run_filter_with(args: &FilterArgs, evidence: &mut dyn Evidence) -> Result<()> {
    let mut reference = args.reference.as_deref().map(Reference::open).transpose()?;
    let report = filter_vcf_report(
        &args.input,
        &args.output,
        evidence,
        reference.as_mut(),
        &args.options,
        args.spectrum.is_some(),
        args.metrics.is_some(),
    )?;
    if let Some(path) = &args.metrics {
        write_metrics(path, &report.metrics)?;
    }
    if let (Some(path), Some(spectrum)) = (&args.spectrum, &report.spectrum) {
        spectrum.write_pdf(path, &report.sample)?;
    }
    Ok(())
}

/// Filter the calls with molecules piled up by `builder` from the BAM's
/// records, under the mapping and base quality floors of `args`.
pub fn run_filter_on<S: RecordSource>(
    args: &FilterArgs,
    builder: StreamingPileupBuilder<'_, S>,
) -> Result<()> {
    let mut evidence = PileupEvidence::new(builder, &args.pileup);
    run_filter_with(args, &mut evidence)
}

/// Whether a BAM can be opened again and read on its own: a regular file,
/// not a stream or a descriptor such as `/dev/stdin`.
fn rereadable(path: &Path) -> bool {
    std::fs::canonicalize(path).is_ok_and(|path| !path.starts_with("/dev") && path.is_file())
}

/// Filter the calls with the BAM named by `args`, streamed through
/// streampile, and, when it is a regular file and copied damage runs under
/// the `chaff` model, read again beside it for its single-strand profile; a
/// profile that fails leaves the priors to the calls, with a warning, as
/// the pileup reports the BAM's faults itself.
pub fn run_filter(args: &FilterArgs) -> Result<()> {
    let mut reader = noodles::bam::io::reader::Builder
        .build_from_path(&args.bam)
        .with_context(|| format!("failed to open BAM: {:?}", args.bam))?;
    let header = reader
        .read_header()
        .context("failed to read the BAM header")?;
    let builder = StreamingPileupBuilder::new(reader, &header).map_err(|error| match error {
        streampile::Error::NotCoordinateSorted { .. } => anyhow!(
            "the BAM must be coordinate sorted (@HD SO:coordinate): {:?}",
            args.bam
        ),
        error => error.into(),
    })?;
    let options = &args.options;
    let reference = match &args.reference {
        Some(reference) if options.takes_chance() => reference,
        _ => return run_filter_on(args, builder),
    };
    if !rereadable(&args.bam) {
        info!("the BAM is not a regular file chaff can read twice, so it learns its copied-damage priors from the calls alone");
        return run_filter_on(args, builder);
    }
    let stop = AtomicBool::new(false);
    std::thread::scope(|scope| {
        let profiling = scope.spawn(|| {
            profile_library(
                &args.bam,
                reference,
                &options.copied_damage.classes,
                &args.pileup,
                &stop,
            )
        });
        let pending: PendingLibrary<'_> = Box::new(move || {
            let profile = profiling
                .join()
                .map_err(|_| anyhow!("profiling the BAM's single-strand consensus panicked"))?;
            Ok(profile.unwrap_or_else(|error| {
                log::warn!("the BAM's single-strand consensus could not be profiled, so chaff learns its copied-damage priors from the calls alone: {error:#}");
                None
            }))
        });
        let mut evidence = PileupEvidence::new(builder, &args.pileup).with_library(pending);
        let result = run_filter_with(args, &mut evidence);
        stop.store(true, Ordering::Relaxed);
        result
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evidence::MoleculeTable;
    use crate::testing::{gt, write_fasta, Variant, VcfBuilder};

    fn read_records(path: &Path) -> (vcf::Header, Vec<RecordBuf>) {
        let mut reader = VariantReader::open(path).unwrap();
        let header = reader.read_header().unwrap();
        let mut records = Vec::new();
        let mut record = RecordBuf::default();
        while reader.read_record(&header, &mut record).unwrap() != 0 {
            records.push(record.clone());
        }
        (header, records)
    }

    fn float(record: &RecordBuf, key: &str) -> Option<f32> {
        match record.info().get(key) {
            Some(Some(Value::Float(f))) => Some(*f),
            _ => None,
        }
    }

    #[test]
    fn test_resolve_sample() {
        let dir = tempfile::tempdir().unwrap();
        let path = VcfBuilder::new(&["tumor", "normal"]).write(&dir.path().join("a.vcf"));
        let mut reader = VariantReader::open(&path).unwrap();
        let header = reader.read_header().unwrap();
        assert_eq!(
            resolve_sample(&header, Some("normal"), false).unwrap(),
            (Some(1), "normal".to_string())
        );
        assert!(resolve_sample(&header, None, false).is_err());
        assert!(resolve_sample(&header, Some("WhoDis"), false).is_err());
        let pooled = (None, POOLED_SAMPLE.to_string());
        assert_eq!(resolve_sample(&header, None, true).unwrap(), pooled);
        assert!(resolve_sample(&header, Some("tumor"), true).is_err());
        let path = VcfBuilder::new(&[]).write(&dir.path().join("b.vcf"));
        let header = VariantReader::open(&path).unwrap().read_header().unwrap();
        assert_eq!(resolve_sample(&header, None, false).unwrap(), pooled);
        assert!(resolve_sample(&header, Some("tumor"), false).is_err());
    }

    #[test]
    fn test_coordinate_order() {
        let mut header = vcf::Header::default();
        for name in ["chr1", "chr2"] {
            header.contigs_mut().insert(name.into(), Default::default());
        }
        let mut order = CoordinateOrder::new(&header);
        order.check("chr1", 5).unwrap();
        order.check("chr1", 5).unwrap();
        order.check("chr2", 1).unwrap();
        assert!(order.check("chr1", 9).is_err());
        let mut order = CoordinateOrder::new(&vcf::Header::default());
        order.check("chrB", 5).unwrap();
        order.check("chrA", 1).unwrap();
        assert!(order.check("chrB", 6).is_err());
    }

    #[test]
    fn test_copied_damage_end_to_end_on_a_molecule_table() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(1006, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");

        let mut table = MoleculeTable::new();
        let at = |base, d| Molecule::new(base, 90, d, 149 - d);
        for pos in [1002, 1006] {
            let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
            if pos == 1002 {
                molecules.extend((0..6).map(|d| at(b'T', d)));
            } else {
                molecules.extend((0..150).step_by(25).map(|d| at(b'T', d)));
            }
            table.insert("chr1", pos, molecules);
        }
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            copied_damage_threshold: Some(0.05),
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();

        let (header, records) = read_records(&output);
        assert!(header.infos().contains_key(CopiedDamage::INFO_POSTERIOR));
        assert!(header.filters().contains_key(CopiedDamage::FILTER));
        assert!(!header.infos().contains_key(EndRepairFillIn::INFO));
        let artifact = &records[0];
        let mutation = &records[1];
        assert!(float(artifact, CopiedDamage::INFO_POSTERIOR).unwrap() < 0.05);
        assert!(artifact.filters().as_ref().contains(CopiedDamage::FILTER));
        assert!(float(mutation, CopiedDamage::INFO_POSTERIOR).unwrap() > 0.5);
        assert!(!mutation.filters().as_ref().contains(CopiedDamage::FILTER));
        assert_eq!(
            artifact.info().get(CopiedDamage::INFO_ALT),
            Some(Some(&Value::Array(Array::Integer(vec![Some(6), Some(6)]))))
        );

        let strata: Vec<(&str, u64)> = rows.iter().map(|r| (r.stratum.as_str(), r.calls)).collect();
        assert_eq!(
            strata,
            [
                ("C>T:CpG", 1),
                ("C>T:non-CpG", 1),
                ("G>T:CpG", 0),
                ("G>T:non-CpG", 0)
            ]
        );
    }

    /// Without an alternate molecule, A-tailing has no evidence, so under the
    /// `chaff` model the call gets no posterior and is never filtered, while
    /// the `fgbio` model keeps fgbio's posterior from its prior alone.
    #[test]
    fn test_a_tailing_without_an_alternate_molecule_has_no_chaff_posterior() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        let molecules: Vec<Molecule> = (0..20).map(|d| Molecule::new(b'G', 30, d, 90)).collect();
        table.insert("chr1", 10, molecules);
        for (model, scored) in [(Model::Chaff, false), (Model::Fgbio, true)] {
            let options = FilterOptions {
                filters: vec![FilterKind::ATailing],
                model,
                a_tailing_threshold: Some(1.0),
                ..FilterOptions::default()
            };
            let output = dir.path().join("out.vcf");
            filter_vcf(&input, &output, &mut table.clone(), None, &options).unwrap();
            let (_, records) = read_records(&output);
            assert_eq!(
                float(&records[0], ATailing::INFO).is_some(),
                scored,
                "{model}"
            );
            let filtered = records[0].filters().as_ref().contains(ATailing::FILTER);
            assert_eq!(filtered, scored, "{model}");
        }
    }

    /// A learned decay with no call to learn from, either no call at all or
    /// only calls without an alternate molecule, keeps its default, and the
    /// header says so rather than calling it learned.
    #[test]
    fn test_a_decay_without_calls_is_not_called_learned() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut reference = Reference::open(&reference).unwrap();
        let mut unmeasured = VcfBuilder::new(&["tumor"]);
        unmeasured.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let mut table = MoleculeTable::new();
        table.insert(
            "chr1",
            1002,
            (0..20).map(|d| Molecule::new(b'C', 30, d, 90)).collect(),
        );
        for (name, vcf) in [
            ("empty", VcfBuilder::new(&["tumor"])),
            ("unmeasured", unmeasured),
        ] {
            let input = vcf.write(&dir.path().join(format!("{name}.vcf")));
            let output = dir.path().join(format!("{name}.out.vcf"));
            let options = FilterOptions::default();
            filter_vcf(
                &input,
                &output,
                &mut table.clone(),
                Some(&mut reference),
                &options,
            )
            .unwrap();
            let (header, _) = read_records(&output);
            for id in [CopiedDamage::INFO_POSTERIOR, EndRepairFillIn::INFO] {
                let description = header.infos()[id].description();
                assert!(
                    description.contains("the default without a call to learn it from"),
                    "{name}: {description}"
                );
                assert!(
                    !description.contains("learned from the calls"),
                    "{name}: {description}"
                );
            }
        }
    }

    /// An SNV whose genotype calls nothing is scored as heterozygous, while a
    /// homozygous alternate SNV is left as it was.
    #[test]
    fn test_an_snv_without_a_called_genotype_is_scored() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", ".")]));
        vcf.add(Variant::new(20, &["G", "T"], vec![gt("tumor", "1/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        for pos in [10, 20] {
            let mut molecules: Vec<Molecule> =
                (0..20).map(|d| Molecule::new(b'G', 30, d, 90)).collect();
            molecules.push(Molecule::new(b'T', 30, 0, 90));
            table.insert("chr1", pos, molecules);
        }
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        for name in ["out.vcf", "out.bcf"] {
            let output = dir.path().join(name);
            filter_vcf(&input, &output, &mut table.clone(), None, &options).unwrap();
            let (_, records) = read_records(&output);
            assert!(
                float(&records[0], EndRepairFillIn::INFO).is_some(),
                "{name}"
            );
            assert!(
                float(&records[1], EndRepairFillIn::INFO).is_none(),
                "{name}"
            );
        }
    }

    #[test]
    fn test_bcf_and_bgzf_outputs_round_trip() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        let mut molecules: Vec<Molecule> =
            (0..20).map(|d| Molecule::new(b'G', 30, d, 90)).collect();
        molecules.push(Molecule::new(b'T', 30, 0, 90));
        table.insert("chr1", 10, molecules);
        let options = FilterOptions {
            filters: vec![FilterKind::ATailing, FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        for name in ["out.bcf", "out.vcf.gz"] {
            let output = dir.path().join(name);
            filter_vcf(&input, &output, &mut table.clone(), None, &options).unwrap();
            let (header, records) = read_records(&output);
            assert!(header.infos().contains_key(EndRepairFillIn::INFO), "{name}");
            assert_eq!(records.len(), 1, "{name}");
            assert!(
                float(&records[0], EndRepairFillIn::INFO).is_some(),
                "{name}"
            );
            assert!(float(&records[0], ATailing::INFO).is_some(), "{name}");
        }
    }

    #[test]
    fn test_an_output_written_over_its_input_holds_every_call() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(20, &["G", "T"], vec![gt("tumor", "0/1")]));
        let path = vcf.write(&dir.path().join("calls.vcf"));
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        filter_vcf(&path, &path, &mut MoleculeTable::new(), None, &options).unwrap();
        let (header, records) = read_records(&path);
        assert!(header.infos().contains_key(EndRepairFillIn::INFO));
        assert_eq!(records.len(), 2);
        let names: Vec<_> = std::fs::read_dir(dir.path()).unwrap().collect();
        assert_eq!(names.len(), 1, "{names:?}");
    }

    #[test]
    fn test_a_ref_that_differs_from_the_reference_fasta_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1003, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        let options = FilterOptions::default();
        let error = filter_vcf(
            &input,
            &output,
            &mut MoleculeTable::new(),
            Some(&mut reference),
            &options,
        )
        .unwrap_err();
        let message = format!("{error:#}");
        assert!(message.contains("chr1:1003"), "{message}");
        assert!(message.contains("REF C"), "{message}");
        assert!(message.contains("has G"), "{message}");
    }

    /// A call whose molecules all sit far from the template ends takes no NaN
    /// into the prior, so the other call in its stratum keeps its posterior.
    #[test]
    fn test_a_call_far_from_every_end_leaves_its_stratum_finite() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(20, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let mut table = MoleculeTable::new();
        let mut near: Vec<Molecule> = (0..40).map(|d| Molecule::new(b'G', 30, d, 60)).collect();
        near.push(Molecule::new(b'T', 30, 3, 60));
        table.insert("chr1", 10, near);
        let mut far = vec![Molecule::new(b'G', 30, 900, 900); 40];
        far.push(Molecule::new(b'T', 30, 900, 900));
        table.insert("chr1", 20, far);
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            end_repair_fill_in: EndRepairFillIn::new(1.0),
            ..FilterOptions::default()
        };
        let rows = filter_vcf(&input, &output, &mut table, None, &options).unwrap();
        let (_, records) = read_records(&output);
        for record in &records {
            let erfap = float(record, EndRepairFillIn::INFO).unwrap();
            assert!(erfap.is_finite(), "{erfap}");
        }
        assert!(rows[0].artifact_fraction.unwrap().is_finite());
    }

    /// Two calls on a few duplex molecules each, all a VCF holds, whose
    /// alternate molecules sit a few bases nearer the end than every
    /// reference molecule but none within 30 bases of it, are no end repair
    /// fill-in at a 5-base scale: their pool is their own molecules, so only
    /// the even spread of their 200-base templates bounds `W`.
    #[test]
    fn test_alternates_far_from_the_end_of_a_thin_one_sided_pool_pass() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["C", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(20, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let at = |base, d: usize| Molecule::new(base, 40, d, 199 - d);
        let mut table = MoleculeTable::new();
        for (pos, refs, alts) in [
            (10, vec![35, 38, 41, 44, 47, 50], vec![31, 32]),
            (20, vec![36, 40, 44], vec![30, 33]),
        ] {
            let mut molecules: Vec<Molecule> = refs.into_iter().map(|d| at(b'C', d)).collect();
            molecules.extend(alts.into_iter().map(|d| at(b'T', d)));
            table.insert("chr1", pos, molecules);
        }
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            end_repair_fill_in: EndRepairFillIn::new(5.0),
            end_repair_fill_in_threshold: Some(0.5),
            ..FilterOptions::default()
        };
        filter_vcf(&input, &output, &mut table, None, &options).unwrap();
        let (_, records) = read_records(&output);
        for record in &records {
            let erfap = float(record, EndRepairFillIn::INFO).unwrap();
            assert!(erfap > 0.5, "{erfap}");
            assert!(record.filters().as_ref().is_empty());
        }
    }

    /// Alternate molecules that copied damage cannot place, here without the
    /// template's far end, leave the call without a posterior or FILTER under
    /// either model; its counts still show that none was measured.
    #[test]
    fn test_copied_damage_without_a_measured_alternate_molecule_is_unscored() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACATTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let mut table = MoleculeTable::new();
        let mut molecules: Vec<Molecule> = (0..100)
            .map(|d| Molecule::new(b'C', 40, d, 150 - d))
            .collect();
        molecules.extend((0..5).map(|d| Molecule {
            right: None,
            ..Molecule::new(b'T', 40, 40 + d, 0)
        }));
        table.insert("chr1", 1002, molecules);
        for model in [Model::Fgbio, Model::Chaff] {
            let options = FilterOptions {
                filters: vec![FilterKind::CopiedDamage],
                copied_damage_threshold: Some(0.05),
                model,
                ..FilterOptions::default()
            };
            let mut reference = Reference::open(&reference).unwrap();
            filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
            let (_, records) = read_records(&output);
            let record = &records[0];
            assert_eq!(float(record, CopiedDamage::INFO_POSTERIOR), None, "{model}");
            assert_eq!(float(record, CopiedDamage::INFO_RATIO), None, "{model}");
            assert!(record.filters().as_ref().is_empty(), "{model}");
            assert_eq!(
                record.info().get(CopiedDamage::INFO_ALT),
                Some(Some(&Value::Array(Array::Integer(vec![Some(0), Some(0)])))),
            );
        }
    }

    /// Two calls whose alternate molecules each sit as their own reference
    /// molecules do are no asymmetry, however different the two calls are; one
    /// congruent alternate molecule with no congruent reference molecule is
    /// weak evidence, not certainty.
    #[test]
    fn test_the_asymmetry_test_compares_each_call_with_its_own_references() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACATTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        for pos in [1002, 1010, 1018] {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let near = |base| Molecule::new(base, 40, 10, 100);
        let far = |base| Molecule::new(base, 40, 100, 10);
        let molecules = |refs: (usize, usize), alts: (usize, usize)| -> Vec<Molecule> {
            let mut molecules = vec![near(b'C'); refs.0];
            molecules.extend(vec![far(b'C'); refs.1]);
            molecules.extend(vec![near(b'T'); alts.0]);
            molecules.extend(vec![far(b'T'); alts.1]);
            molecules
        };
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            ..FilterOptions::default()
        };
        let mut table = MoleculeTable::new();
        table.insert("chr1", 1002, molecules((100, 900), (1, 9)));
        table.insert("chr1", 1010, molecules((90, 10), (90, 10)));
        let mut reference = Reference::open(&reference).unwrap();
        let mut p_value = |table: &mut MoleculeTable| {
            let rows = filter_vcf(&input, &output, table, Some(&mut reference), &options).unwrap();
            let row = rows.iter().find(|r| r.stratum == "C>T:non-CpG").unwrap();
            row.asymmetry_p_value.unwrap()
        };
        let p = p_value(&mut table);
        assert!(p > 0.1, "{p}");

        let mut table = MoleculeTable::new();
        table.insert("chr1", 1018, molecules((0, 50), (1, 0)));
        let p = p_value(&mut table);
        assert!((p - 1.0 / 52.0).abs() < 1e-12, "{p}");
    }

    /// Copied damage whose copies reach `d` with probability `exp(-d / 20)`
    /// teaches a scale near 20 bases, learned from its calls alongside true
    /// mutations whose alternate molecules sit anywhere.
    #[test]
    fn test_a_learned_scale_recovers_the_simulated_one() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(500));
        let mut state: u64 = 0x5eed;
        let mut uniform = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        for call in 0..200 {
            let pos = 1002 + 8 * call;
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let at = |base, d: usize| Molecule::new(base, 40, d, 199 - d);
            let mut molecules: Vec<Molecule> = (0..200).map(|d| at(b'C', d)).collect();
            let mut alternates = 0;
            while alternates < 5 {
                let d = (uniform() * 200.0) as usize;
                if call % 2 == 1 || uniform() < (-(d as f64) / 20.0).exp() {
                    molecules.push(at(b'T', d));
                    alternates += 1;
                }
            }
            table.insert("chr1", pos, molecules);
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let scale = rows[0].distance.unwrap();
        assert!((scale - 20.0).abs() < 3.0, "{scale}");
        let fraction = rows[0].artifact_fraction.unwrap();
        assert!((fraction - 0.5).abs() < 0.1, "{fraction}");
    }

    /// End repair fill-in starts from 5 bases on a duplex consensus and from
    /// 15 on templates copied from one strand: real mutations alone, their
    /// alternate molecules far from either end, hold no artifact to move it.
    #[test]
    fn test_a_duplex_consensus_starts_end_repair_fill_in_from_its_own_scale() {
        use crate::classes::Strand;
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let sites: Vec<usize> = (0..40).map(|call| 1002 + 8 * call).collect();
        for &pos in &sites {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        for (origin, default) in [
            (None, EndRepairFillIn::DUPLEX_FALLBACK_SCALE),
            (Some(Strand::Forward), EndRepairFillIn::FALLBACK_SCALE),
        ] {
            let at = |base, d: usize| {
                let m = Molecule::new(base, 40, d, 199 - d);
                origin.map_or(m, |strand| m.from_strand(strand))
            };
            let mut table = MoleculeTable::new();
            for &pos in &sites {
                let mut molecules: Vec<Molecule> = (0..200).map(|d| at(b'C', d)).collect();
                molecules.extend([60, 100, 140].map(|d| at(b'T', d)));
                table.insert("chr1", pos, molecules);
            }
            let options = FilterOptions {
                filters: vec![FilterKind::EndRepairFillIn],
                ..FilterOptions::default()
            };
            let rows = filter_vcf(&input, &output, &mut table, None, &options).unwrap();
            let scale = rows[0].distance.unwrap();
            assert!((scale - default).abs() < 0.1, "{origin:?}: {scale}");
        }
    }

    /// Three deep real calls, whose alternate molecules sit a few bases nearer
    /// the ends of a duplex consensus than their reference molecules do, as
    /// mapping bias can leave them, don't outweigh forty single-molecule
    /// artifacts on a template's terminal base: end repair fill-in learns a
    /// scale near that base, and flags the artifacts but not the deep calls.
    #[test]
    fn test_deep_calls_do_not_stretch_a_terminal_base_decay() {
        let dir = tempfile::tempdir().unwrap();
        let templates = |base, length: usize, copies: usize| -> Vec<Molecule> {
            (0..length)
                .flat_map(|d| (0..copies).map(move |_| Molecule::new(base, 40, d, length - 1 - d)))
                .collect()
        };
        let sites: Vec<usize> = (0..43).map(|call| 1002 + 8 * call).collect();
        let (deep, terminal) = sites.split_at(3);
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        for &pos in deep {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules = templates(b'C', 200, 25);
            molecules.extend(templates(b'T', 170, 25));
            table.insert("chr1", pos, molecules);
        }
        for &pos in terminal {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules = templates(b'C', 200, 1);
            molecules.push(Molecule::new(b'T', 40, 0, 199));
            table.insert("chr1", pos, molecules);
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        let rows = filter_vcf(&input, &output, &mut table, None, &options).unwrap();
        let scale = rows[0].distance.unwrap();
        assert!(scale < 2.0, "{scale}");
        let (_, records) = read_records(&output);
        for record in &records {
            let pos = record.variant_start().map(usize::from).unwrap();
            let posterior = float(record, EndRepairFillIn::INFO).unwrap();
            if deep.contains(&pos) {
                assert!(posterior > 0.95, "{pos}: {posterior}");
            } else {
                assert!(posterior <= 0.05, "{pos}: {posterior}");
            }
        }
    }

    /// Artifacts only ever on a duplex consensus template's terminal base,
    /// one molecule each, teach end repair fill-in a scale under half a base,
    /// so the next base in carries under a seventh of the terminal base's
    /// weight.
    #[test]
    fn test_a_terminal_base_artifact_learns_a_scale_under_a_base() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        for call in 0..40 {
            let pos = 1002 + 8 * call;
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules: Vec<Molecule> = (0..200)
                .map(|d| Molecule::new(b'C', 40, d, 199 - d))
                .collect();
            molecules.push(Molecule::new(b'T', 40, 0, 199));
            table.insert("chr1", pos, molecules);
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        let rows = filter_vcf(&input, &output, &mut table, None, &options).unwrap();
        let scale = rows[0].distance.unwrap();
        assert!(scale < 0.5, "{scale}");
    }

    /// Each stratum's expected mutations and expected artifacts are the sums of
    /// its calls' posteriors and their complements, a call without a
    /// posterior counting as a mutation, so together they count its calls,
    /// and the expected mutations match the calls' own `CDAP` values plus
    /// one per call without one.
    #[test]
    fn test_expected_mutations_sum_the_posteriors() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        let alternates = [[0, 1, 2, 3], [10, 50, 90, 130], [20, 60, 100, 140]];
        for (pos, distances) in [1002, 1010, 1018].into_iter().zip(alternates) {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
            molecules.extend(distances.map(|d| at(b'T', d)));
            table.insert("chr1", pos, molecules);
        }
        vcf.add(Variant::new(1026, &["C", "T"], vec![gt("tumor", "0/1")]));
        table.insert("chr1", 1026, (0..4).map(|d| at(b'T', d)).collect());
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let (_, records) = read_records(&output);
        let cdap: Vec<f64> = records
            .iter()
            .filter_map(|r| float(r, CopiedDamage::INFO_POSTERIOR).map(f64::from))
            .collect();
        assert_eq!(cdap.len(), 3);
        let row = &rows[0];
        assert_eq!(row.calls, 4);
        assert!(
            (row.expected_mutations + row.expected_artifacts - 4.0).abs() < 1e-9,
            "{row:?}"
        );
        let expected = cdap.iter().sum::<f64>() + 1.0;
        assert!(
            (row.expected_mutations - expected).abs() < 0.01,
            "{} vs {expected}",
            row.expected_mutations
        );
    }

    /// A second run on a first run's output would keep the first run's FILTERs
    /// under the second run's header lines, so chaff refuses a VCF that already
    /// declares an INFO or FILTER of a filter it is asked to run.
    #[test]
    fn test_a_vcf_annotated_by_a_filter_is_refused_by_it() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let first = dir.path().join("first.vcf");
        let second = dir.path().join("second.vcf");
        let a_tailing = FilterOptions {
            filters: vec![FilterKind::ATailing],
            ..FilterOptions::default()
        };
        let mut table = MoleculeTable::new();
        filter_vcf(&input, &first, &mut table, None, &a_tailing).unwrap();
        let error = filter_vcf(&first, &second, &mut table, None, &a_tailing).unwrap_err();
        let message = format!("{error:#}");
        assert!(message.contains("INFO ATAP"), "{message}");
        assert!(message.contains("FILTER ATailingArtifact"), "{message}");
        assert!(!second.exists());
        let end_repair = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        filter_vcf(&first, &second, &mut table, None, &end_repair).unwrap();
    }

    #[test]
    fn test_bcf_and_bgzf_inputs_score_as_a_plain_vcf_does() {
        let dir = tempfile::tempdir().unwrap();
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(10, &["G", "T"], vec![gt("tumor", "0/1")]));
        let plain = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        let mut molecules: Vec<Molecule> =
            (0..20).map(|d| Molecule::new(b'G', 30, d, 90)).collect();
        molecules.push(Molecule::new(b'T', 30, 0, 90));
        table.insert("chr1", 10, molecules);
        let copy = FilterOptions {
            filters: Vec::new(),
            ..FilterOptions::default()
        };
        let options = FilterOptions {
            filters: vec![FilterKind::ATailing, FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        let scored = |input: &Path| {
            let output = dir.path().join("out.vcf");
            filter_vcf(input, &output, &mut table.clone(), None, &options).unwrap();
            let (_, records) = read_records(&output);
            let record = &records[0];
            (
                float(record, ATailing::INFO),
                float(record, EndRepairFillIn::INFO),
            )
        };
        let expected = scored(&plain);
        assert!(expected.0.is_some() && expected.1.is_some());
        for name in ["in.bcf", "in.vcf.gz"] {
            let input = dir.path().join(name);
            filter_vcf(&plain, &input, &mut table.clone(), None, &copy).unwrap();
            assert_eq!(scored(&input), expected, "{name}");
        }
    }

    #[test]
    fn test_copied_damage_requires_a_reference() {
        let dir = tempfile::tempdir().unwrap();
        let input = VcfBuilder::new(&["tumor"]).write(&dir.path().join("in.vcf"));
        let error = filter_vcf(
            &input,
            &dir.path().join("out.vcf"),
            &mut MoleculeTable::new(),
            None,
            &FilterOptions::default(),
        )
        .unwrap_err();
        assert!(error.to_string().contains("reference"), "{error}");
    }

    /// A duplex BAM of 40 read pairs over the reference `ACGTTCAA` repeated
    /// on chr1, three with a C>T at 1002, and with both strands'
    /// single-strand consensus when `tagged`.
    fn duplex_bam(dir: &Path, tagged: bool) -> PathBuf {
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::value::Array;
        use noodles::sam::alignment::record_buf::data::field::Value as Field;
        use streampile::testing::{Pair, SamBuilder};
        let sequence = "ACGTTCAA".repeat(250);
        let (mut scratch, mut reads) = (
            SamBuilder::new().read_length(50),
            SamBuilder::new().read_length(50),
        );
        for i in 0..40usize {
            let (start1, start2) = (961 + i, 1041 + i);
            let mut first = sequence[start1 - 1..start1 + 49].to_string();
            if i < 3 {
                first.replace_range(1002 - start1..1003 - start1, "T");
            }
            let second = sequence[start2 - 1..start2 + 49].to_string();
            let pair = Pair::at(start1, start2).bases1(first).bases2(second);
            for mut record in scratch.add_pair(pair) {
                if tagged {
                    let bases = String::from_utf8(record.sequence().as_ref().to_vec()).unwrap();
                    let depths = Field::Array(Array::Int16(vec![3; bases.len()]));
                    let data = record.data_mut();
                    data.insert(Tag::new(b'a', b'c'), Field::from(bases.clone()));
                    data.insert(Tag::new(b'b', b'c'), Field::from(bases));
                    data.insert(Tag::new(b'a', b'd'), depths.clone());
                    data.insert(Tag::new(b'b', b'd'), depths);
                }
                reads.extend([record]);
            }
        }
        let bam = dir.join(if tagged { "tagged.bam" } else { "plain.bam" });
        reads.write_bam(&bam).unwrap();
        bam
    }

    /// A duplex consensus BAM that carries both strands' single-strand consensus
    /// is profiled beside the calls: its copied damage takes the chance prior
    /// and its metrics the library's rates, while the same consensus without the
    /// tags scores as before.
    #[test]
    fn test_a_duplex_bam_with_single_strand_consensus_is_profiled() {
        let dir = tempfile::tempdir().unwrap();
        let fasta = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let run = |tagged: bool| {
            let args = FilterArgs {
                input: input.clone(),
                output: dir.path().join("out.vcf"),
                bam: duplex_bam(dir.path(), tagged),
                reference: Some(fasta.clone()),
                metrics: Some(dir.path().join("out.tsv")),
                spectrum: None,
                pileup: PileupOptions::default(),
                options: FilterOptions {
                    filters: vec![FilterKind::CopiedDamage],
                    ..FilterOptions::default()
                },
            };
            run_filter(&args).unwrap();
            let (header, _) = read_records(&args.output);
            let description = header.infos()[CopiedDamage::INFO_POSTERIOR]
                .description()
                .to_string();
            let metrics = std::fs::read_to_string(args.metrics.unwrap()).unwrap();
            let row: Vec<String> = metrics
                .lines()
                .nth(1)
                .unwrap()
                .split('\t')
                .map(String::from)
                .collect();
            (description, row)
        };
        let (description, row) = run(true);
        assert!(description.contains("chance explains"), "{description}");
        assert_eq!(row[2], "C>T:CpG");
        assert!(
            [18, 19, 21, 22].iter().all(|&i| !row[i].is_empty()),
            "{row:?}"
        );
        let (description, row) = run(false);
        assert!(
            description.contains("learned per sample and stratum"),
            "{description}"
        );
        assert!(row[18..23].iter().all(String::is_empty), "{row:?}");
    }

    /// A run without a copied-damage call reads the library's profile only
    /// for the metrics, whose copied-damage rows then carry its rates with
    /// no call, and without them filters its calls without waiting for the
    /// profile, as a run with a copied-damage call waits for its priors.
    #[test]
    fn test_a_run_without_a_copied_damage_call_waits_for_the_library_only_for_the_metrics() {
        use std::cell::Cell;
        let dir = tempfile::tempdir().unwrap();
        let fasta = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let bam = duplex_bam(dir.path(), true);
        let vcf = |name: &str, pos: usize, alleles: &[&str]| {
            let mut vcf = VcfBuilder::new(&["tumor"]);
            vcf.add(Variant::new(pos, alleles, vec![gt("tumor", "0/1")]));
            vcf.write(&dir.path().join(name))
        };
        let undamaged = vcf("undamaged.vcf", 1001, &["A", "G"]);
        let damaged = vcf("damaged.vcf", 1002, &["C", "T"]);
        let tsv = dir.path().join("out.tsv");
        let args = |input: &Path, metrics: Option<&Path>| FilterArgs {
            input: input.to_path_buf(),
            output: dir.path().join("out.vcf"),
            bam: bam.clone(),
            reference: Some(fasta.clone()),
            metrics: metrics.map(Path::to_path_buf),
            spectrum: None,
            pileup: PileupOptions::default(),
            options: FilterOptions::default(),
        };

        run_filter(&args(&undamaged, Some(&tsv))).unwrap();
        let metrics = std::fs::read_to_string(&tsv).unwrap();
        let row: Vec<&str> = metrics
            .lines()
            .map(|line| line.split('\t').collect::<Vec<_>>())
            .find(|row| row[1] == "copied-damage" && row[2] == "C>T:CpG")
            .unwrap();
        assert_eq!(row[3], "0", "{row:?}");
        assert!([18, 19, 22].iter().all(|&i| !row[i].is_empty()), "{row:?}");
        std::fs::remove_file(&tsv).unwrap();
        run_filter(&args(&undamaged, None)).unwrap();
        assert!(!tsv.exists());
        let (_, records) = read_records(&dir.path().join("out.vcf"));
        assert_eq!(records.len(), 1);

        let waits = |input: &Path, metrics: Option<&Path>| {
            let args = args(input, metrics);
            let mut reader = noodles::bam::io::reader::Builder
                .build_from_path(&args.bam)
                .unwrap();
            let header = reader.read_header().unwrap();
            let builder = StreamingPileupBuilder::new(reader, &header).unwrap();
            let waited = Cell::new(false);
            let pending: PendingLibrary<'_> = Box::new(|| {
                waited.set(true);
                Ok(None)
            });
            let mut evidence = PileupEvidence::new(builder, &args.pileup).with_library(pending);
            run_filter_with(&args, &mut evidence).unwrap();
            waited.get()
        };
        assert!(!waits(&undamaged, None));
        assert!(waits(&undamaged, Some(&tsv)));
        assert!(waits(&damaged, None));
    }

    /// A library whose duplex C>T changes at CpG fall together by chance at
    /// nearly every position with two of them makes two-molecule calls
    /// there artifacts, whatever their few molecules say, unless
    /// `--copied-damage-prior learned` keeps the learned fraction, with the
    /// same metrics; a library where chance explains none of them leaves the
    /// learned fraction in charge, and so does a stratum it has no profile
    /// for.
    #[test]
    fn test_a_library_profile_sets_copied_damage_priors_by_chance() {
        use crate::simplex::{LibraryProfile, StratumProfile};
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        for (i, pos) in (1002..1800).step_by(8).take(20).enumerate() {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
            molecules.extend([at(b'T', 20 + i), at(b'T', 90 + i)]);
            table.insert("chr1", pos, molecules);
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let profile = |positions: [u64; 4]| {
            let mut stratum = StratumProfile {
                molecules: 1_000_000,
                strand_molecules: 1_000_000,
                single_strand_changes: 100,
                ..StratumProfile::default()
            };
            for (k, count) in positions.into_iter().enumerate() {
                stratum.changes += k as u64 * count;
                stratum.positions.insert((1000, k as u32), count);
            }
            let mut library = LibraryProfile::default();
            library.strata.insert("C>T:CpG".to_string(), stratum);
            library
        };
        let run_with = |library: Option<LibraryProfile>, prior: CopiedDamagePrior| {
            let mut table = table.clone();
            if let Some(library) = library {
                table.set_library(library);
            }
            let output = dir.path().join("out.vcf");
            let mut reference = Reference::open(&reference).unwrap();
            let mut options = options.clone();
            options.copied_damage.prior = prior;
            let rows =
                filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
            let (header, records) = read_records(&output);
            let description = header.infos()[CopiedDamage::INFO_POSTERIOR]
                .description()
                .to_string();
            let cdap: Vec<f64> = records
                .iter()
                .map(|r| f64::from(float(r, CopiedDamage::INFO_POSTERIOR).unwrap()))
                .collect();
            (
                rows[0].clone(),
                cdap.iter().sum::<f64>() / cdap.len() as f64,
                description,
            )
        };
        let run = |library| run_with(library, CopiedDamagePrior::Chance);
        let (learned, learned_real, learned_text) = run(None);
        assert_eq!(learned.chance_fraction, None);
        assert_eq!(learned.change_rate, None);
        assert!(
            learned_text.contains("learned per sample and stratum"),
            "{learned_text}"
        );

        let (damaged, damaged_real, damaged_text) = run(Some(profile([607, 303, 76, 14])));
        assert!(damaged.chance_fraction.unwrap() > 0.8, "{damaged:?}");
        assert!(
            damaged_real < learned_real / 2.0,
            "{damaged_real} vs {learned_real}"
        );
        assert_eq!(damaged.change_rate, Some(4.97e-4));
        assert_eq!(damaged.single_strand_rate, Some(1e-4));
        assert!((damaged.conversion_ratio.unwrap() - 4.97).abs() < 1e-9);
        assert!(damaged.chance_excess.unwrap() < 0.05, "{damaged:?}");
        assert!(damaged_text.contains("chance explains"), "{damaged_text}");

        let kept = run_with(
            Some(profile([607, 303, 76, 14])),
            CopiedDamagePrior::Learned,
        );
        let profiled = |row: &StratumMetrics| {
            (
                row.change_rate,
                row.single_strand_rate,
                row.conversion_ratio,
                row.chance_fraction,
                row.chance_excess,
            )
        };
        assert_eq!(profiled(&kept.0), profiled(&damaged));
        assert!((kept.1 - learned_real).abs() < 1e-6, "{kept:?}");
        assert_eq!(kept.2, learned_text);

        let (clean, clean_real, _) = run(Some(profile([980, 10, 10, 0])));
        assert!(clean.chance_fraction.unwrap() < damaged.chance_fraction.unwrap() / 2.0);
        assert!(clean_real > damaged_real, "{clean_real} vs {damaged_real}");

        let mut other = profile([607, 303, 76, 14]);
        let stratum = other.strata.remove("C>T:CpG").unwrap();
        other.strata.insert("G>T:CpG".to_string(), stratum);
        let (unprofiled, unprofiled_real, unprofiled_text) = run(Some(other));
        assert_eq!(unprofiled.chance_fraction, None);
        assert_eq!(unprofiled_text, learned_text);
        assert!((unprofiled_real - learned_real).abs() < 1e-6);
    }

    /// Every stratum of an enabled filter has a metrics row, so the table is
    /// rectangular across libraries: a stratum without a call counts none,
    /// learns no fraction of its own, and still carries the library's rates,
    /// as it does when no call at all is scored for copied damage.
    #[test]
    fn test_a_stratum_without_a_call_keeps_its_row_and_the_library_rates() {
        use crate::testing::poisson_stratum;
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
        molecules.extend([at(b'T', 20), at(b'T', 90)]);
        let mut table = MoleculeTable::new();
        table.insert("chr1", 1002, molecules);
        let mut library = LibraryProfile::default();
        for stratum in ["C>T:CpG", "G>T:non-CpG"] {
            let profile = poisson_stratum(&[700], 100_000.0, 1e-4, 0);
            library.strata.insert(stratum.to_string(), profile);
        }
        table.set_library(library);
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage, FilterKind::ATailing],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let keys: Vec<(&str, &str, u64)> = rows
            .iter()
            .map(|r| (r.filter.as_str(), r.stratum.as_str(), r.calls))
            .collect();
        assert_eq!(
            keys,
            [
                ("copied-damage", "C>T:CpG", 1),
                ("copied-damage", "C>T:non-CpG", 0),
                ("copied-damage", "G>T:CpG", 0),
                ("copied-damage", "G>T:non-CpG", 0),
                ("a-tailing", "C>A", 0),
                ("a-tailing", "C>T", 1),
                ("a-tailing", "T>A", 0),
            ]
        );
        let (scored, empty) = (&rows[0], &rows[3]);
        assert_eq!(empty.sample, "tumor");
        assert_eq!(
            (empty.filtered, empty.alt_molecules, empty.ref_molecules),
            (0, 0, 0)
        );
        assert_eq!(
            (empty.expected_artifacts, empty.expected_mutations),
            (0.0, 0.0)
        );
        assert_eq!(empty.artifact_fraction, None);
        assert_eq!(empty.asymmetry_p_value, None);
        assert_eq!(empty.chance_fraction, None);
        assert_eq!(empty.distance, scored.distance);
        assert_eq!(
            empty.filter_artifact_fraction,
            scored.filter_artifact_fraction
        );
        assert!(empty.filter_artifact_fraction.is_some(), "{empty:?}");
        assert!(empty.change_rate.is_some(), "{empty:?}");
        assert_eq!(empty.single_strand_rate, scored.single_strand_rate);
        assert!(empty.chance_excess.is_some(), "{empty:?}");
        assert!(rows[1].change_rate.is_none(), "{:?}", rows[1]);

        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1001, &["A", "G"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("undamaged.vcf"));
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        assert_eq!(rows.len(), 7);
        assert!(rows.iter().all(|r| r.calls == 0), "{rows:?}");
        assert_eq!(rows[0].change_rate, scored.change_rate);
        assert_eq!(rows[3].single_strand_rate, scored.single_strand_rate);
    }

    /// A filter without a call learns nothing, so its rows leave the learned
    /// fractions and a learned distance empty rather than report the
    /// starting scale, while a fixed distance or window is still reported.
    #[test]
    fn test_a_filter_without_a_call_reports_no_learned_distance() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let input = VcfBuilder::new(&["tumor"]).write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        let mut run = |options: &FilterOptions| {
            let mut table = MoleculeTable::new();
            filter_vcf(&input, &output, &mut table, Some(&mut reference), options).unwrap()
        };
        let rows = run(&FilterOptions::default());
        assert!(!rows.is_empty());
        for row in &rows {
            assert_eq!(row.calls, 0, "{row:?}");
            assert_eq!(row.artifact_fraction, None, "{row:?}");
            assert_eq!(row.filter_artifact_fraction, None, "{row:?}");
            let window = (row.filter == "a-tailing").then_some(2.0);
            assert_eq!(row.distance, window, "{row:?}");
        }
        let metrics = dir.path().join("metrics.tsv");
        crate::metrics::write_metrics(&metrics, &rows).unwrap();
        let text = std::fs::read_to_string(&metrics).unwrap();
        let fields: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(
            fields[2..10],
            ["C>T:CpG", "0", "0", "", "", "", "0.0", "0.0"]
        );

        let fixed = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(12.0),
                ..CopiedDamage::default()
            },
            ..FilterOptions::default()
        };
        assert!(run(&fixed).iter().all(|r| r.distance == Some(12.0)));
    }

    /// A two-molecule call takes the share of positions chance explains at
    /// its own depth: little where chance rarely puts two changes on one
    /// position, much where it often does, and, at a depth the library has
    /// no positions of, chance's own share at that depth against the real
    /// positions the library's bins hold per position.
    #[test]
    fn test_a_call_takes_the_chance_share_at_its_depth() {
        use crate::testing::poisson_stratum;
        let stratum = poisson_stratum(&[200, 2000], 50_000.0, 1e-4, 100);
        let chances = BTreeMap::from([("C>T:CpG".to_string(), stratum.chance())]);
        let call = |depth| Annotation {
            kind: FilterKind::CopiedDamage,
            hypotheses: vec![Hypothesis {
                parent: b'C',
                molecules: depth,
                stratum: Some("C>T:CpG".to_string()),
                score: Score {
                    log_likelihood_ratio: Some(0.0),
                    alt_molecules: 2,
                    ..Score::default()
                },
                distances: None,
                prior: None,
                chance_prior: None,
                weight: None,
            }],
            fgbio_prior: 0.5,
            ratio: None,
            posterior: None,
            depth,
            changes: 2,
            parents: None,
        };
        let mut calls = vec![vec![call(200)], vec![call(2000)], vec![call(8000)]];
        assign_posteriors(
            &mut calls,
            Model::Chaff,
            CopiedDamagePrior::Chance,
            &chances,
        );
        let priors: Vec<f64> = calls
            .iter()
            .map(|c| c[0].hypotheses[0].prior.unwrap())
            .collect();
        assert!(priors[0] < 0.2, "{priors:?}");
        assert!(priors[1] > 0.85, "{priors:?}");
        assert!(priors[2] > priors[1], "{priors:?}");
    }

    /// A parent whose change the filter scores but whose evidence gives no
    /// ratio drops out of the weighing rather than counting as a parent that
    /// can only have given a mutation, so the other parent's prior is not
    /// diluted by its molecules.
    #[test]
    fn test_a_parent_without_a_ratio_drops_out_of_the_weighing() {
        let hypothesis = |parent, ratio| Hypothesis {
            parent,
            molecules: 100,
            stratum: Some(format!("{}>T", parent as char)),
            score: Score {
                log_likelihood_ratio: ratio,
                alt_molecules: 2,
                ..Score::default()
            },
            distances: None,
            prior: None,
            chance_prior: None,
            weight: None,
        };
        let mut calls = vec![vec![Annotation {
            kind: FilterKind::EndRepairFillIn,
            hypotheses: vec![hypothesis(b'G', None), hypothesis(b'C', Some(1.5))],
            fgbio_prior: 0.5,
            ratio: None,
            posterior: None,
            depth: 202,
            changes: 2,
            parents: Some(vec![b'G', b'C']),
        }]];
        assign_posteriors(
            &mut calls,
            Model::Chaff,
            CopiedDamagePrior::Learned,
            &BTreeMap::new(),
        );
        let annotation = &calls[0][0];
        let scored = &annotation.hypotheses[1];
        assert_eq!(annotation.hypotheses[0].weight, Some(0.0));
        assert_eq!(scored.weight, Some(1.0));
        let expected = posterior_mutation(1.5, scored.prior.unwrap());
        assert_eq!(annotation.posterior, Some(expected));
    }

    /// A call's chance prior counts every alternate molecule with a base at
    /// the quality floor, as the library profile does, including those whose
    /// distances are unknown and that the copied-damage score leaves out, so
    /// a call with three takes the share at three, not the smaller share at
    /// two, where real mutations gather.
    #[test]
    fn test_the_chance_prior_counts_alternate_molecules_as_the_profile_does() {
        use crate::simplex::LibraryProfile;
        use crate::testing::poisson_stratum;
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        let stratum = poisson_stratum(&[700], 100_000.0, 1e-3, 3_000);
        let (expected, observed) = stratum.chance().at(2);
        let run = |third: Molecule| {
            let mut molecules: Vec<Molecule> = (0..600).map(|d| at(b'C', d % 150)).collect();
            molecules.extend([at(b'T', 20), at(b'T', 90), third]);
            let mut table = MoleculeTable::new();
            table.insert("chr1", 1002, molecules);
            let mut library = LibraryProfile::default();
            library
                .strata
                .insert("C>T:CpG".to_string(), stratum.clone());
            table.set_library(library);
            let output = dir.path().join("out.vcf");
            let mut reference = Reference::open(&reference).unwrap();
            let rows =
                filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
            (rows[0].alt_molecules, rows[0].chance_fraction.unwrap())
        };
        let unknown = Molecule {
            left: None,
            right: None,
            ..at(b'T', 0)
        };
        let (measured, prior) = run(unknown);
        assert_eq!(measured, 2);
        assert!(prior > expected / observed as f64 + 0.05, "{prior}");
        let (measured, known) = run(at(b'T', 50));
        assert_eq!(measured, 3);
        assert!((prior - known).abs() < 1e-3, "{prior} vs {known}");
    }

    /// A het-like call on 45 of 82 molecules, which the profile would call
    /// germline, keeps the learned prior, and so the CDAP it has without a
    /// profile, even in a library where chance explains nearly every position
    /// as deep with 8 or more changes.
    #[test]
    fn test_a_germline_like_call_keeps_the_learned_prior() {
        use crate::simplex::MAX_CHANGES;
        use crate::simplex::{germline, negative_binomial, LibraryProfile, StratumProfile};
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        let mut molecules: Vec<Molecule> = (0..37).map(|i| at(b'C', i * 4)).collect();
        molecules.extend((0..45).map(|i| at(b'T', (i * 3 + 1) % 150)));
        let mut table = MoleculeTable::new();
        table.insert("chr1", 1002, molecules);
        let mut stratum = StratumProfile::default();
        for k in (0..).take_while(|&k| !germline(k, 82)) {
            let count = (100_000.0 * negative_binomial(k, 0.8, 0.3)).round() as u64;
            stratum.positions.insert((82, k), count);
            stratum.strand_positions.insert((82, k), count);
            stratum.molecules += 82 * count;
            stratum.changes += u64::from(k) * count;
            stratum.strand_molecules += 82 * count;
            stratum.single_strand_changes += u64::from(k) * count;
        }
        let (expected, observed) = stratum.chance().at_depth(82, MAX_CHANGES);
        assert!(expected / observed as f64 > 0.9, "{expected} {observed}");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            ..FilterOptions::default()
        };
        let run = |library: Option<LibraryProfile>| {
            let mut table = table.clone();
            if let Some(library) = library {
                table.set_library(library);
            }
            let output = dir.path().join("out.vcf");
            let mut reference = Reference::open(&reference).unwrap();
            let rows =
                filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
            let (_, records) = read_records(&output);
            let cdap = f64::from(float(&records[0], CopiedDamage::INFO_POSTERIOR).unwrap());
            (rows[0].clone(), cdap)
        };
        let mut library = LibraryProfile::default();
        library.strata.insert("C>T:CpG".to_string(), stratum);
        let (row, cdap) = run(Some(library));
        assert!(cdap > 0.95, "{cdap}");
        assert_eq!(row.chance_fraction, row.artifact_fraction);
        assert_eq!(run(None).1, cdap);
    }

    /// A lone change is as likely a copied lesion as a mutation on one
    /// molecule, so a one-molecule call keeps the learned fraction however
    /// damaged the library.
    #[test]
    fn test_one_molecule_calls_keep_the_learned_fraction() {
        use crate::simplex::{LibraryProfile, StratumProfile};
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        let at = |base, d| Molecule::new(base, 40, d, 149 - d);
        for (i, pos) in (1002..1800).step_by(8).take(20).enumerate() {
            vcf.add(Variant::new(pos, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
            molecules.push(at(b'T', 5 * i));
            table.insert("chr1", pos, molecules);
        }
        let input = vcf.write(&dir.path().join("in.vcf"));
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let mut stratum = StratumProfile::default();
        for (k, count) in [(0, 607), (1, 303), (2, 76), (3, 14)] {
            stratum.molecules += 1000 * count;
            stratum.changes += k * count;
            stratum.positions.insert((1000, k as u32), count);
        }
        let mut library = LibraryProfile::default();
        library.strata.insert("C>T:CpG".to_string(), stratum);
        table.set_library(library);
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        assert!(rows[0].change_rate.is_some(), "{:?}", rows[0]);
        let (chance, learned) = (
            rows[0].chance_fraction.unwrap(),
            rows[0].artifact_fraction.unwrap(),
        );
        assert!((chance - learned).abs() < 1e-12, "{chance} vs {learned}");
    }

    /// The spectrum counts each heterozygous SNV in its channel, read from the
    /// pyrimidine, whatever its FILTER, weighs each by its posterior, and, with
    /// a threshold, keeps the calls no threshold flags.
    #[test]
    fn test_the_spectrum_counts_scored_snvs_before_and_after_filtering() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &"ACGTTCAA".repeat(250));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1002, &["C", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant {
            filters: vec!["LowQD".to_string()],
            ..Variant::new(1006, &["C", "T"], vec![gt("tumor", "0/1")])
        });
        vcf.add(Variant::new(1010, &["C", "T"], vec![gt("tumor", "1/1")]));
        vcf.add(Variant::new(1014, &["C", "CA"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let output = dir.path().join("out.vcf");
        let mut table = MoleculeTable::new();
        let at = |base, d| Molecule::new(base, 90, d, 149 - d);
        for pos in [1002, 1006] {
            let mut molecules: Vec<Molecule> = (0..150).map(|d| at(b'C', d)).collect();
            if pos == 1002 {
                molecules.extend((0..6).map(|d| at(b'T', d)));
            } else {
                molecules.extend((0..150).step_by(25).map(|d| at(b'T', d)));
            }
            table.insert("chr1", pos, molecules);
        }
        let mut reference = Reference::open(&reference).unwrap();
        let (acg, tca) = (16 * 2 + 2, 16 * 2 + 12);
        for threshold in [Some(0.05), None] {
            let options = FilterOptions {
                filters: vec![FilterKind::CopiedDamage],
                copied_damage: CopiedDamage {
                    distance: Distance::Bases(30.0),
                    ..CopiedDamage::default()
                },
                copied_damage_threshold: threshold,
                ..FilterOptions::default()
            };
            let report = filter_vcf_report(
                &input,
                &output,
                &mut table.clone(),
                Some(&mut reference),
                &options,
                true,
                false,
            )
            .unwrap();
            let spectrum = report.spectrum.unwrap();
            assert_eq!(spectrum.before.iter().sum::<f64>(), 2.0);
            assert_eq!((spectrum.before[acg], spectrum.before[tca]), (1.0, 1.0));
            let weighted = &spectrum.weighted;
            let others: f64 = weighted.iter().sum::<f64>() - weighted[acg] - weighted[tca];
            assert_eq!(others, 0.0);
            let (_, records) = read_records(&output);
            let cdap =
                |i: usize| f64::from(float(&records[i], CopiedDamage::INFO_POSTERIOR).unwrap());
            assert!((weighted[acg] - cdap(0)).abs() < 1e-3, "{spectrum:?}");
            assert!((weighted[tca] - cdap(1)).abs() < 1e-3, "{spectrum:?}");
            match (threshold, spectrum.passing) {
                (Some(_), Some(passing)) => assert_eq!((passing[acg], passing[tca]), (0.0, 1.0)),
                (None, None) => {}
                (_, passing) => panic!("{threshold:?} {passing:?}"),
            }
        }
    }

    /// A reference of one 20-base unit repeated, whose bases at offsets 5,
    /// 10, 14, and 17 of each unit are a `G` between `T` and `G`, a `C`
    /// before a `G`, a `G` between two `A`s, and a `T` after a `C`.
    const UNIT: &str = "AAAATGGAAACGAAGACTAA";

    /// A 150 bp molecule whose leftmost base is `d` bases before the site.
    fn at(base: u8, d: usize) -> Molecule {
        Molecule::new(base, 90, d, 149 - d)
    }

    /// Reference molecules spread evenly along 150 bp templates, `n` of them.
    fn spread(base: u8, n: usize) -> Vec<Molecule> {
        (0..n).map(|d| at(base, d % 150)).collect()
    }

    /// Six alternate molecules whose templates start within 6 bases of the
    /// site, as copied damage on the forward strand puts them.
    fn crowding(base: u8) -> Vec<Molecule> {
        (0..6).map(|d| at(base, d)).collect()
    }

    /// The `T[G]G` site at 1006 on a sample homozygous for `C` there, with
    /// alternate `T` molecules crowding the `C` strand's 5' end, and the same
    /// site of the next unit, at 1026, on a sample carrying REF and a `C` on
    /// three molecules, too few for a parent, with the same alternates.
    fn parent_allele_fixture(dir: &Path) -> (PathBuf, PathBuf, MoleculeTable) {
        let reference = write_fasta(dir, "chr1", &UNIT.repeat(100));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1006, &["G", "T"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(1026, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.join("in.vcf"));
        let mut table = MoleculeTable::new();
        let mut homozygous = spread(b'C', 150);
        homozygous.extend(crowding(b'T'));
        table.insert("chr1", 1006, homozygous);
        let mut minor = spread(b'G', 150);
        minor.extend(spread(b'C', 3));
        minor.extend(crowding(b'T'));
        table.insert("chr1", 1026, minor);
        (reference, input, table)
    }

    fn characters(record: &RecordBuf, key: &str) -> Option<Vec<char>> {
        match record.info().get(key) {
            Some(Some(Value::Array(Array::Character(values)))) => values.iter().copied().collect(),
            _ => None,
        }
    }

    /// A `G>T` call on a sample homozygous for `C` is a `C>T` at a CpG,
    /// scored against the `C` molecules and listed in `PA`, while the site
    /// beside it, whose `C` is on too few molecules, keeps REF and its `G>T`
    /// class.
    #[test]
    fn test_a_call_is_scored_from_the_base_the_sample_carries_in_place_of_ref() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = parent_allele_fixture(dir.path());
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage, FilterKind::EndRepairFillIn],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            copied_damage_threshold: Some(0.05),
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();

        let (header, records) = read_records(&output);
        assert!(header.infos().contains_key(PARENT_INFO));
        let (homozygous, heterozygous) = (&records[0], &records[1]);
        assert_eq!(characters(homozygous, PARENT_INFO), Some(vec!['C']));
        assert_eq!(characters(heterozygous, PARENT_INFO), None);
        assert!(float(homozygous, CopiedDamage::INFO_POSTERIOR).unwrap() < 0.05);
        assert!(homozygous.filters().as_ref().contains(CopiedDamage::FILTER));
        assert_eq!(
            homozygous.info().get(CopiedDamage::INFO_REF),
            Some(Some(&Value::Array(Array::Integer(vec![
                Some(30),
                Some(150)
            ]))))
        );
        assert_eq!(
            heterozygous.info().get(CopiedDamage::INFO_REF),
            Some(Some(&Value::Array(Array::Integer(vec![
                Some(30),
                Some(150)
            ]))))
        );
        assert!(float(homozygous, EndRepairFillIn::INFO).is_some());

        let calls = |filter: &str, stratum: &str| {
            rows.iter()
                .find(|r| r.filter == filter && r.stratum == stratum)
                .map(|r| r.calls)
                .unwrap()
        };
        assert_eq!(calls("copied-damage", "C>T:CpG"), 1);
        assert_eq!(calls("copied-damage", "G>T:non-CpG"), 1);
        assert_eq!(calls("end-repair-fill-in", "C>T"), 1);
        assert_eq!(calls("end-repair-fill-in", "C>A"), 1);
    }

    /// The `fgbio` model scores every call from REF, as fgbio does, so the
    /// same call has no reference molecules, no posterior, and no `PA`.
    #[test]
    fn test_the_fgbio_model_keeps_ref() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = parent_allele_fixture(dir.path());
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            model: Model::Fgbio,
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let (header, records) = read_records(&output);
        assert!(!header.infos().contains_key(PARENT_INFO));
        assert_eq!(characters(&records[0], PARENT_INFO), None);
        assert_eq!(float(&records[0], CopiedDamage::INFO_POSTERIOR), None);
        assert_eq!(
            records[0].info().get(CopiedDamage::INFO_REF),
            Some(Some(&Value::Array(Array::Integer(vec![Some(0), Some(0)]))))
        );
        let strata: Vec<(&str, u64)> = rows.iter().map(|r| (r.stratum.as_str(), r.calls)).collect();
        assert_eq!(
            strata,
            [
                ("C>T:CpG", 0),
                ("C>T:non-CpG", 0),
                ("G>T:CpG", 0),
                ("G>T:non-CpG", 2)
            ]
        );
    }

    /// The spectrum counts a call scored from the base in place of REF in
    /// that base's channel: the `T[C]G` C>T of the homozygous site, where the
    /// `G>T` between `T` and `G` of the site beside it reads as a C>A at
    /// `C[C]A`.
    #[test]
    fn test_the_spectrum_counts_a_call_in_its_parent_allele_channel() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = parent_allele_fixture(dir.path());
        let output = dir.path().join("out.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let report = filter_vcf_report(
            &input,
            &output,
            &mut table,
            Some(&mut reference),
            &options,
            true,
            false,
        )
        .unwrap();
        let spectrum = report.spectrum.unwrap();
        let (tcg, cca) = (16 * 2 + 4 * 3 + 2, 4);
        assert_eq!(spectrum.before.iter().sum::<f64>(), 2.0);
        assert_eq!((spectrum.before[tcg], spectrum.before[cca]), (1.0, 1.0));
    }

    /// A call no enabled filter scores still moves to its parent allele's
    /// channel: with A-tailing alone, a `G>C` on a sample homozygous for `A`
    /// counts as an A>C, as the `G>T` it scores does as an A>T.
    #[test]
    fn test_the_spectrum_channel_does_not_depend_on_the_filters() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &UNIT.repeat(100));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1006, &["G", "C"], vec![gt("tumor", "0/1")]));
        vcf.add(Variant::new(1026, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        for (pos, alt) in [(1006, b'C'), (1026, b'T')] {
            let mut molecules = spread(b'A', 150);
            molecules.extend(crowding(alt));
            table.insert("chr1", pos, molecules);
        }
        let options = FilterOptions {
            filters: vec![FilterKind::ATailing],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        let output = dir.path().join("out.vcf");
        let report = filter_vcf_report(
            &input,
            &output,
            &mut table,
            Some(&mut reference),
            &options,
            true,
            false,
        )
        .unwrap();
        let before = report.spectrum.unwrap().before;
        let (prev, next) = (Some(b'T'), Some(b'G'));
        let a_to_c = channel(prev, b'A', b'C', next).unwrap();
        let a_to_t = channel(prev, b'A', b'T', next).unwrap();
        assert_eq!(before.iter().sum::<f64>(), 2.0);
        assert_eq!((before[a_to_c], before[a_to_t]), (1.0, 1.0));
        let (_, records) = read_records(&output);
        assert_eq!(characters(&records[0], PARENT_INFO), None);
        assert_eq!(characters(&records[1], PARENT_INFO), Some(vec!['A']));
    }

    /// `PA` describes the molecules, not a filter, so a later run of another
    /// filter on a run's output is not refused for it and writes the same
    /// base again.
    #[test]
    fn test_a_later_run_keeps_the_parent_allele() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = parent_allele_fixture(dir.path());
        let first = dir.path().join("first.vcf");
        let second = dir.path().join("second.vcf");
        let options = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        filter_vcf(&input, &first, &mut table, Some(&mut reference), &options).unwrap();
        let again = FilterOptions {
            filters: vec![FilterKind::ATailing],
            ..FilterOptions::default()
        };
        filter_vcf(&first, &second, &mut table, None, &again).unwrap();
        let (header, records) = read_records(&second);
        assert!(header.infos().contains_key(PARENT_INFO));
        assert_eq!(characters(&records[0], PARENT_INFO), Some(vec!['C']));
        assert_eq!(characters(&records[1], PARENT_INFO), None);
        assert!(float(&records[0], ATailing::INFO).is_some());
    }

    /// A rerun under the `fgbio` model scores every call from REF, so it
    /// clears the `PA` an earlier run wrote on each call it scores.
    #[test]
    fn test_a_rerun_from_ref_clears_the_parent_allele() {
        let dir = tempfile::tempdir().unwrap();
        let (_, input, mut table) = parent_allele_fixture(dir.path());
        let first = dir.path().join("first.vcf");
        let second = dir.path().join("second.vcf");
        let end_repair = FilterOptions {
            filters: vec![FilterKind::EndRepairFillIn],
            ..FilterOptions::default()
        };
        filter_vcf(&input, &first, &mut table, None, &end_repair).unwrap();
        assert_eq!(
            characters(&read_records(&first).1[0], PARENT_INFO),
            Some(vec!['C'])
        );
        let fgbio = FilterOptions {
            filters: vec![FilterKind::ATailing],
            model: Model::Fgbio,
            ..FilterOptions::default()
        };
        filter_vcf(&first, &second, &mut table, None, &fgbio).unwrap();
        assert_eq!(characters(&read_records(&second).1[0], PARENT_INFO), None);
    }

    /// A `PA` declared other than chaff declares it, as by another tool, is
    /// refused rather than written over, and a copied-damage rerun names
    /// `CDPW` among the INFO to remove.
    #[test]
    fn test_a_foreign_parent_allele_and_an_earlier_weight_are_refused() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = parent_allele_fixture(dir.path());
        let first = dir.path().join("first.vcf");
        let foreign = dir.path().join("foreign.vcf");
        let second = dir.path().join("second.vcf");
        let copied = FilterOptions {
            filters: vec![FilterKind::CopiedDamage],
            ..FilterOptions::default()
        };
        let mut reference = Reference::open(&reference).unwrap();
        filter_vcf(&input, &first, &mut table, Some(&mut reference), &copied).unwrap();
        let error =
            filter_vcf(&first, &second, &mut table, Some(&mut reference), &copied).unwrap_err();
        assert!(format!("{error:#}").contains("INFO CDPW"), "{error:#}");
        let text = std::fs::read_to_string(&first).unwrap();
        let renamed = text.replace(
            "The bases the alternate allele may have arisen from",
            "Another tool's PA",
        );
        assert_ne!(text, renamed);
        std::fs::write(&foreign, renamed).unwrap();
        let a_tailing = FilterOptions {
            filters: vec![FilterKind::ATailing],
            ..FilterOptions::default()
        };
        let error = filter_vcf(&foreign, &second, &mut table, None, &a_tailing).unwrap_err();
        assert!(format!("{error:#}").contains("INFO PA"), "{error:#}");
        filter_vcf(&first, &second, &mut table, None, &a_tailing).unwrap();
    }

    /// Four `C>T` calls at CpG with alternates crowding the 5' end and four
    /// `G>T` calls at non-CpG with alternates spread like the references, so
    /// the first stratum learns a high artifact fraction and the second a low
    /// one, and, when `with_both` is set, two calls on a sample carrying REF
    /// and another base: at 1086 a `G>T` where `C` holds 150 molecules to
    /// `G`'s 100, with alternates crowding the 5' end both classes share, and
    /// at 1098 a `T>A` beside 150 `G` molecules, whose `G>A` is a `C>T` at a
    /// CpG on the reverse strand, with alternates crowding that strand's 5'
    /// end, the template's right end, while `T>A` is no damage class.
    fn both_parents_fixture(dir: &Path, with_both: bool) -> (PathBuf, PathBuf, MoleculeTable) {
        let reference = write_fasta(dir, "chr1", &UNIT.repeat(100));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        let mut table = MoleculeTable::new();
        for unit in 0..4 {
            let cpg = 1011 + 20 * unit;
            vcf.add(Variant::new(cpg, &["C", "T"], vec![gt("tumor", "0/1")]));
            let mut artifact = spread(b'C', 150);
            artifact.extend(crowding(b'T'));
            table.insert("chr1", cpg, artifact);
            let non_cpg = 1015 + 20 * unit;
            vcf.add(Variant::new(non_cpg, &["G", "T"], vec![gt("tumor", "0/1")]));
            let mut mutation = spread(b'G', 150);
            mutation.extend((0..150).step_by(25).map(|d| at(b'T', d)));
            table.insert("chr1", non_cpg, mutation);
        }
        if with_both {
            vcf.add(Variant::new(1086, &["G", "T"], vec![gt("tumor", "0/1")]));
            let mut shared = spread(b'G', 100);
            shared.extend(spread(b'C', 150));
            shared.extend(crowding(b'T'));
            table.insert("chr1", 1086, shared);
            vcf.add(Variant::new(1098, &["T", "A"], vec![gt("tumor", "0/1")]));
            let mut one_sided = spread(b'T', 150);
            one_sided.extend(spread(b'G', 150));
            one_sided.extend((0..6).map(|d| at(b'A', 149 - d)));
            table.insert("chr1", 1098, one_sided);
        }
        let input = vcf.write(&dir.join("in.vcf"));
        (reference, input, table)
    }

    fn both_parents_options() -> FilterOptions {
        FilterOptions {
            filters: vec![FilterKind::CopiedDamage, FilterKind::EndRepairFillIn],
            copied_damage: CopiedDamage {
                distance: Distance::Bases(30.0),
                ..CopiedDamage::default()
            },
            copied_damage_threshold: Some(0.05),
            ..FilterOptions::default()
        }
    }

    /// A call on a sample carrying REF and another base is scored under
    /// both: `PA` holds REF then the other base, `CDPW` the other base's
    /// weight, which its 150
    /// molecules against 100 and its stratum's higher artifact fraction put
    /// well above half, so `CDAC` and `CDRC` count its hypothesis and the
    /// call is counted in its stratum; the alternates crowding the shared 5'
    /// end make the call an artifact under either parent.
    #[test]
    fn test_a_call_on_both_alleles_weighs_each_parent_by_molecules_and_prior() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = both_parents_fixture(dir.path(), true);
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        let options = both_parents_options();
        let rows = filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let (header, records) = read_records(&output);
        assert!(header.infos().contains_key(WEIGHT_INFO));
        let shared = &records[8];
        assert_eq!(characters(shared, PARENT_INFO), Some(vec!['G', 'C']));
        let weight = float(shared, WEIGHT_INFO).unwrap();
        let odds = |stratum: &str| {
            let row = rows
                .iter()
                .find(|r| r.filter == "copied-damage" && r.stratum == stratum)
                .unwrap();
            let fraction = row.artifact_fraction.unwrap();
            fraction / (1.0 - fraction)
        };
        let (other, reference) = (150.0 * odds("C>T:CpG"), 100.0 * odds("G>T:non-CpG"));
        let expected = other / (other + reference);
        assert!(
            (f64::from(weight) - expected).abs() <= 5e-4,
            "{weight} vs {expected}"
        );
        assert!(expected > 0.6, "{expected}");
        assert!(float(shared, CopiedDamage::INFO_POSTERIOR).unwrap() < 0.05);
        assert!(shared.filters().as_ref().contains(CopiedDamage::FILTER));
        assert_eq!(
            shared.info().get(CopiedDamage::INFO_REF),
            Some(Some(&Value::Array(Array::Integer(vec![
                Some(30),
                Some(150)
            ]))))
        );
        assert!(float(shared, EndRepairFillIn::INFO).is_some());
        for record in &records[..8] {
            assert_eq!(characters(record, PARENT_INFO), None);
            assert_eq!(float(record, WEIGHT_INFO), None);
        }
        let calls = |stratum: &str| {
            rows.iter()
                .find(|r| r.filter == "copied-damage" && r.stratum == stratum)
                .map(|r| r.calls)
                .unwrap()
        };
        assert_eq!((calls("C>T:CpG"), calls("G>T:non-CpG")), (6, 4));
    }

    /// Calls on two parents teach no scale, so where every call is one, a
    /// learned distance falls back to each filter's default, the reads'
    /// rather than a duplex consensus's for end repair fill-in, and the call
    /// is still scored with it.
    #[test]
    fn test_only_two_parent_calls_fall_back_to_the_default_scale() {
        let dir = tempfile::tempdir().unwrap();
        let reference = write_fasta(dir.path(), "chr1", &UNIT.repeat(100));
        let mut vcf = VcfBuilder::new(&["tumor"]);
        vcf.add(Variant::new(1086, &["G", "T"], vec![gt("tumor", "0/1")]));
        let input = vcf.write(&dir.path().join("in.vcf"));
        let mut table = MoleculeTable::new();
        let mut shared = spread(b'G', 100);
        shared.extend(spread(b'C', 150));
        shared.extend(crowding(b'T'));
        table.insert("chr1", 1086, shared);
        let options = FilterOptions {
            filters: vec![FilterKind::CopiedDamage, FilterKind::EndRepairFillIn],
            copied_damage: CopiedDamage {
                distance: Distance::Learned,
                ..CopiedDamage::default()
            },
            end_repair_fill_in: EndRepairFillIn {
                distance: Distance::Learned,
            },
            ..FilterOptions::default()
        };
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let (header, records) = read_records(&output);
        let description = |id: &str| header.infos().get(id).unwrap().description().to_string();
        for (id, scale) in [
            (CopiedDamage::INFO_POSTERIOR, CopiedDamage::FALLBACK_SCALE),
            (
                EndRepairFillIn::INFO,
                EndRepairFillIn::fallback_scale(false),
            ),
        ] {
            let expected = format!(
                "a {} bp decay, the default without a call to learn it from,",
                significant(scale, 3)
            );
            assert!(description(id).contains(&expected), "{}", description(id));
        }
        assert_eq!(characters(&records[0], PARENT_INFO), Some(vec!['G', 'C']));
        assert!(float(&records[0], CopiedDamage::INFO_POSTERIOR).is_some());
        assert!(float(&records[0], EndRepairFillIn::INFO).is_some());
    }

    /// A parent whose change is no damage class can only have given a
    /// mutation: the other parent takes the whole weight, and the call's
    /// prior is the other parent's diluted by REF's share, so the same
    /// evidence leaves a higher posterior than on a sample without REF.
    #[test]
    fn test_a_parent_outside_the_damage_classes_only_dilutes_the_prior() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, input, mut table) = both_parents_fixture(dir.path(), true);
        let output = dir.path().join("out.vcf");
        let mut reference = Reference::open(&reference).unwrap();
        let options = both_parents_options();
        filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
        let (_, records) = read_records(&output);
        let one_sided = &records[9];
        assert_eq!(characters(one_sided, PARENT_INFO), Some(vec!['T', 'G']));
        assert_eq!(float(one_sided, WEIGHT_INFO), Some(1.0));
        assert_eq!(
            one_sided.info().get(CopiedDamage::INFO_ALT),
            Some(Some(&Value::Array(Array::Integer(vec![Some(6), Some(6)]))))
        );
        let diluted = float(one_sided, CopiedDamage::INFO_POSTERIOR).unwrap();
        let mut alone = table.clone();
        alone.insert("chr1", 1098, {
            let mut molecules = spread(b'G', 150);
            molecules.extend((0..6).map(|d| at(b'A', 149 - d)));
            molecules
        });
        let undiluted = dir.path().join("alone.vcf");
        filter_vcf(
            &input,
            &undiluted,
            &mut alone,
            Some(&mut reference),
            &options,
        )
        .unwrap();
        let (_, records) = read_records(&undiluted);
        assert_eq!(characters(&records[9], PARENT_INFO), Some(vec!['G']));
        assert_eq!(float(&records[9], WEIGHT_INFO), None);
        let whole = float(&records[9], CopiedDamage::INFO_POSTERIOR).unwrap();
        assert!(diluted > whole, "{diluted} {whole}");
        assert!(diluted < 0.2, "{diluted}");
    }

    /// A call with two parents takes its priors from the strata the
    /// single-parent calls teach and teaches none itself: every learned
    /// fraction and scale is the same with and without the two calls.
    #[test]
    fn test_a_call_on_both_alleles_teaches_no_stratum() {
        let dir = tempfile::tempdir().unwrap();
        let options = FilterOptions {
            copied_damage: CopiedDamage {
                distance: Distance::Learned,
                ..CopiedDamage::default()
            },
            ..both_parents_options()
        };
        let learned = |with_both: bool| {
            let (reference, input, mut table) = both_parents_fixture(dir.path(), with_both);
            let output = dir.path().join("out.vcf");
            let mut reference = Reference::open(&reference).unwrap();
            let rows =
                filter_vcf(&input, &output, &mut table, Some(&mut reference), &options).unwrap();
            rows.into_iter()
                .map(|r| (r.filter, r.stratum, r.artifact_fraction, r.distance))
                .collect::<Vec<_>>()
        };
        assert_eq!(learned(true), learned(false));
    }

    #[test]
    fn test_the_spectrum_requires_a_reference() {
        let dir = tempfile::tempdir().unwrap();
        let input = VcfBuilder::new(&["tumor"]).write(&dir.path().join("in.vcf"));
        let options = FilterOptions {
            filters: vec![FilterKind::ATailing],
            ..FilterOptions::default()
        };
        let output = dir.path().join("out.vcf");
        let mut table = MoleculeTable::new();
        let error = filter_vcf_report(&input, &output, &mut table, None, &options, true, false)
            .unwrap_err();
        assert!(
            error.to_string().contains("the spectrum needs a reference"),
            "{error}"
        );
    }
}
