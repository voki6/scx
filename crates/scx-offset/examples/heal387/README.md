# Plane replacements next to a paired round

Run from this branch’s workspace root with the repository toolchain.

    cargo run --release -p scx-offset --example heal387

The input is a synthetic SCX record. A radius 0.5 mm round on two edges of a deformed Boolean result leaves 13 faces and 32 edges. The example replaces the planes of faces 2 and 3 together and then repeats the edit on the same input with the order reversed. Each plane moves 0.5 mm inward along its own normal.

This is the edit behind [SCX #387](https://github.com/tangency-labs/scx/pull/387). The near-collapsed end row belongs to NURBS face 12 at the join with cylinder 6 along edge 13. The cost of proving the join and the subsequent refusal to heal the blend are separate issues.

Output on top of 4ef41dc79 in both selection orders

    [0, 1] Err(Local(Refused(Delete(IncompleteChain { face: FaceId(9) }))))
    [1, 0] Err(Local(Refused(Delete(IncompleteChain { face: FaceId(9) }))))
