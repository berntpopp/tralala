//! Parameter validation of the long-read mutation section.

use super::LongMutParams;
use crate::genotype::ShortModelParams;

#[test]
fn unusable_values_are_rejected() {
    let with = |edit: fn(&mut LongMutParams)| {
        let mut p = ShortModelParams::default();
        edit(&mut p.mut_long);
        p.validate()
    };
    assert!(with(|_| {}).is_ok());
    let bad: [fn(&mut LongMutParams); 6] = [
        |p| p.max_carrier_miss = 0.0,
        |p| p.max_carrier_miss = f64::NAN,
        |p| p.hap_min_reads = 1,
        |p| p.hap_min_tagged_frac = 1.5,
        |p| p.dropout_min_tagged = 0,
        |p| p.dropout_max_minor_frac = 0.6,
    ];
    for (i, edit) in bad.into_iter().enumerate() {
        let err = with(edit).err().unwrap_or_default();
        assert!(err.contains("mut_long."), "case {i}: {err:?}");
    }
}
