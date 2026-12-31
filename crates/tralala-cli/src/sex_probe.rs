//! The `--sex auto` probe of a long-read run: chromosome depth from a spread of catalogue loci.

use tralala_core::catalog::{ChromClass, Karyotype, LocusSpec, SexInferenceParams};
use tralala_io::harvest::LongReadSession;

use crate::run::batch::BatchEnv;

/// Maximum loci sampled per class (`Autosome`, non-PAR `chrX`) for upfront `--sex auto` probing.
const SEX_PROBE_PER_CLASS: usize = 48;

/// The karyotype and `chrX`/autosome depth ratio, if enough loci carry reads; whether any read is paired.
pub(super) type SexProbe = (Option<(Karyotype, f64)>, bool);

fn strided_pick(indices: &[usize], limit: usize) -> Vec<usize> {
    if indices.len() <= limit {
        return indices.to_vec();
    }
    #[expect(clippy::integer_division, reason = "deterministic even stride")]
    (0..limit)
        .map(|k| indices[k * indices.len() / limit])
        .collect()
}

/// The indices of up to `limit` evenly strided autosomal and `limit` non-PAR `chrX` loci of
/// `(class, start0, end)`.
pub(super) fn pick_spread(
    loci: impl Iterator<Item = (ChromClass, u64, u64)>,
    p: &SexInferenceParams,
    limit: usize,
) -> Vec<usize> {
    let (mut auto, mut chr_x) = (Vec::new(), Vec::new());
    for (i, (class, start0, end)) in loci.enumerate() {
        match class {
            ChromClass::Autosome => auto.push(i),
            ChromClass::X if start0 >= p.x_par1_end && end <= p.x_par2_start => chr_x.push(i),
            _ => {}
        }
    }
    let mut picked = strided_pick(&auto, limit);
    picked.extend(strided_pick(&chr_x, limit));
    picked.sort_unstable();
    picked
}

/// The karyotype by locus depth, and whether the reads are paired, from the loci `pick(limit)`
/// gives for up to `limit` per chromosome class. While too few of them carry reads (a panel
/// under a much larger catalogue) and the catalogue has more, 8 times as many are read. `None`:
/// no loci.
pub(super) fn probe_sex_widening(
    env: &BatchEnv<'_>,
    session: &mut LongReadSession,
    mut pick: impl FnMut(usize) -> Result<Vec<LocusSpec>, String>,
) -> Result<Option<SexProbe>, String> {
    let (sex, win) = (&env.short_model.sex, env.short_model.sink_fetch_window_bp);
    let (mut limit, mut probed, mut found) = (SEX_PROBE_PER_CLASS, 0, None);
    loop {
        let probe = pick(limit)?;
        if probe.len() == probed {
            return Ok(found);
        }
        probed = probe.len();
        let (by_depth, paired) = env
            .pool
            .install(|| session.probe_sex_from_loci(&probe, env.fasta, sex, win))
            .map_err(|e| format!("sex probe harvest failed: {e}"))?;
        found = Some((by_depth, paired));
        let on_x = probe.iter().filter(|l| l.chrom_class == ChromClass::X);
        let on_x = on_x.count();
        let enough = on_x >= sex.min_x_depth_loci && probed - on_x >= sex.min_autosome_depth_loci;
        if by_depth.is_some() || paired || !enough {
            return Ok(found);
        }
        limit = limit.saturating_mul(8);
    }
}
