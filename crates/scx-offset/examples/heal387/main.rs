// Written for solidcorex. Apache-2.0.
//! Simultaneously replace two planes next to a paired round (SCX #387).
use scx_brep::{Document, FaceId, op::PlainCx};
use scx_num::{math::Affine, vector3d::Vec3};
fn main() {
    let doc = Document::default();
    let b = scx_record::read_text(include_str!("notch.scx"), &doc, Default::default()).unwrap();
    assert_eq!((b.faces().len(), b.edges().len()), (13, 32));
    let planes = [
        (
            2,
            Vec3::new(
                0.4998878548776607,
                1.5150811857236939e-5,
                0.010589254754882815,
            ),
        ),
        (3, Vec3::new(0., 0.5, 0.)),
    ]
    .map(|(id, by)| {
        let id = FaceId::from_raw(id);
        (
            id,
            b.face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(by))
                .unwrap()
                .0,
        )
    });

    for indices in [[0, 1], [1, 0]] {
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let targets = indices.map(|i| planes[i].clone());
        let ans = scx_offset::direct::replace_faces(&b, &targets, &mut cx);
        println!(
            "{indices:?} {:?}",
            ans.as_ref().map(|r| r.body.faces().len())
        );
    }
}
