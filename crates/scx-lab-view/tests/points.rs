// Written for solidcorex. Apache-2.0.
//! The viewer's bundled test points (PF5896): every bundled case has its points file, each
//! parses, and each point fits its case and can be picked.

use scx_lab::{Mode, Point, load};
use scx_lab_view::points::Points;
use scx_lab_view::{CASES, POINTS};

#[test]
fn every_bundled_case_has_points_that_can_be_picked() {
    for (name, source) in CASES {
        let Some((_, text)) = POINTS.iter().find(|(n, _)| n == name) else {
            panic!("{name}: no points bundled");
        };
        let mut points = Points::load(Some(text));
        assert_eq!(points.error, None, "{name}");
        assert!(!points.list().is_empty(), "{name}");
        let params = load(source, &Point::new())
            .unwrap_or_else(|e| unreachable!("{name}: {e}"))
            .params;
        for i in 0..points.list().len() {
            let (mut point, mut mode) = (Point::new(), Mode::Prove);
            points
                .pick(i, &params, &mut point, &mut mode)
                .unwrap_or_else(|e| unreachable!("{name}: {e}"));
            // picking set every parameter, and the point is the one picked until an edit
            assert_eq!(point.len(), params.len(), "{name} #{i}");
            assert_eq!(points.current(&point, mode), Some(i));
        }
    }
}
