use super::shared_bound;

/// A few misread ends do not raise the bound; an empty set bounds nothing.
#[test]
fn the_bound_is_one_a_share_of_the_templates_reach() {
    let mut units = vec![40_u32; 18];
    units.extend([50, 60]);
    assert_eq!(shared_bound(units.clone(), 0.1), 50);
    assert_eq!(shared_bound(units.clone(), 0.0), 60);
    assert_eq!(shared_bound(units, 1.0), 40);
    assert_eq!(shared_bound(Vec::new(), 0.1), 0);
}
