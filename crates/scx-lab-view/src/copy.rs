// Written for solidcorex. Apache-2.0.
//! The first edit of a published case makes a copy (row PF5962, Brett 12-20): the shared link
//! should say that someone looked at something other than the cases everybody sees, so the
//! built-in case is never changed. Its edit goes to a copy named `NAME_2` (`NAME_3`, ... the
//! next free), which keeps the case's test points, is stored in the user's cases folder
//! ([`crate::store`]: natively a folder, in the browser the page's storage), and is the case the
//! editor, the view and the address show from then on.
//!
//! Everything here is plain data: the app stores and shows what it returns.

use crate::{Offered, PointsText};
use std::sync::Arc;

/// The longest case name ([`crate::server::case_name_ok`]).
const NAME_MOST: usize = 64;

/// The name of the copy of `origin`: `origin_2`, else `origin_3`, ... the first that is not
/// `taken` (a base name too long to take the suffix is cut, so the name stays a plain case
/// name).
#[must_use]
pub fn copy_name(origin: &str, taken: impl Fn(&str) -> bool) -> String {
    (2_u32..=u32::MAX)
        .map(|n| {
            let suffix = format!("_{n}");
            let keep = NAME_MOST.saturating_sub(suffix.len());
            let base: String = origin.chars().take(keep).collect();
            format!("{base}{suffix}")
        })
        .find(|name| !taken(name))
        .unwrap_or_default()
}

/// Where a case `name` goes in `list`: where the sorted list has it, else (a list in another
/// order, a server's) right after the case it is a copy of, else at the end.
#[must_use]
pub fn insert_position(list: &[Offered], name: &str) -> usize {
    if list.iter().map(|c| &*c.0).is_sorted() {
        return list.partition_point(|c| &*c.0 < name);
    }
    let origin = name
        .rsplit_once('_')
        .filter(|(_, n)| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
        .and_then(|(base, _)| list.iter().position(|c| &*c.0 == base));
    origin.map_or(list.len(), |i| i + 1)
}

/// A copy made by [`first_edit`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Made {
    /// Where the copy is in the list now.
    pub index: usize,
    /// Its name.
    pub name: Arc<str>,
    /// The test points it starts with: those of the case it was copied from, if it had any.
    pub points: Option<Arc<str>>,
}

/// The first edit of the case at `case`, to the script `text`: where that case is published, a
/// copy `NAME_N` of it holding `text` is put into `list` (with the case's test points into
/// `points`) and returned; the case itself is not touched. None where the text is the case's own script, the case is not
/// published (an edit of a copy or of the user's own case stays on that case) or is not there.
pub fn first_edit(
    list: &mut Vec<Offered>,
    points: &mut PointsText,
    case: usize,
    text: &str,
    published: impl Fn(&str) -> bool,
) -> Option<Made> {
    let origin = list.get(case)?.0.clone();
    if !published(&origin) || *list.get(case)?.1 == *text {
        return None;
    }
    let name: Arc<str> = copy_name(&origin, |n| {
        published(n) || list.iter().any(|c| &*c.0 == n) || points.contains_key(n)
    })
    .into();
    let own = points.get(&*origin).cloned();
    if let Some(p) = &own {
        points.insert(name.to_string(), p.clone());
    }
    let index = insert_position(list, &name);
    list.insert(index, (name.clone(), text.into()));
    Some(Made {
        index,
        name,
        points: own,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn list(names: &[&str]) -> Vec<Offered> {
        names.iter().map(|n| ((*n).into(), "// s".into())).collect()
    }

    #[test]
    fn the_copy_is_the_next_free_numbered_name() {
        let taken = |set: &'static [&'static str]| move |n: &str| set.contains(&n);
        assert_eq!(copy_name("a", taken(&[])), "a_2");
        assert_eq!(copy_name("a", taken(&["a_2"])), "a_3");
        // a gap is not filled out of order: the first free number counts up from 2
        assert_eq!(copy_name("a", taken(&["a_3"])), "a_2");
        assert_eq!(copy_name("a", taken(&["a_2", "a_3", "a_4"])), "a_5");
        // a name at the longest is cut to take the suffix and stays a plain case name
        let long = "x".repeat(64);
        let c = copy_name(&long, |_| false);
        assert_eq!(c.len(), 64);
        assert!(c.ends_with("_2") && crate::server::case_name_ok(&c));
    }

    #[test]
    fn the_first_edit_of_a_published_case_makes_a_copy_and_leaves_the_case() {
        let mut l = list(&["a", "b", "c"]);
        let mut pts = PointsText::new();
        pts.insert("b".into(), "points of b".into());
        let published = |n: &str| ["a", "b", "c"].contains(&n);
        let c = first_edit(&mut l, &mut pts, 1, "// edited", published).expect("a copy");
        assert_eq!((&*c.name, c.index), ("b_2", 2));
        assert_eq!(c.points.as_deref(), Some("points of b"));
        // the copy sits after its case, holds the edit, starts with the case's points
        let names: Vec<&str> = l.iter().map(|c| &*c.0).collect();
        assert_eq!(names, ["a", "b", "b_2", "c"]);
        assert_eq!(&*l[2].1, "// edited");
        assert_eq!(&*l[1].1, "// s");
        assert_eq!(pts.get("b_2").map(|p| &**p), Some("points of b"));
        assert_eq!(pts.get("b").map(|p| &**p), Some("points of b"));
        // editing the case again (it is still published) makes the next copy
        let again = first_edit(&mut l, &mut pts, 1, "// again", published).expect("a copy");
        assert_eq!((&*again.name, again.index), ("b_3", 3));
    }

    #[test]
    fn an_edit_of_a_copy_or_a_users_case_makes_no_copy() {
        let mut l = list(&["a", "a_2", "mine"]);
        let mut pts = PointsText::new();
        let published = |n: &str| n == "a";
        assert_eq!(first_edit(&mut l, &mut pts, 1, "// e", published), None);
        assert_eq!(first_edit(&mut l, &mut pts, 2, "// e", published), None);
        assert_eq!(first_edit(&mut l, &mut pts, 9, "// e", published), None);
        // running the script as it is (Ctrl+S, Revert) is no edit
        assert_eq!(first_edit(&mut l, &mut pts, 0, "// s", published), None);
        assert_eq!(l.len(), 3);
        // a case without test points gives its copy none
        let c = first_edit(&mut l, &mut pts, 0, "// e", published).expect("a copy");
        assert_eq!((&*c.name, c.points), ("a_3", None));
    }

    #[test]
    fn a_copy_does_not_take_the_name_of_a_case_a_server_publishes() {
        let mut l = list(&["a", "z"]);
        let mut pts = PointsText::new();
        // connected, `a_2` is a published case that this list does not hold
        let published = |n: &str| ["a", "a_2", "z"].contains(&n);
        let c = first_edit(&mut l, &mut pts, 0, "// e", published).expect("a copy");
        assert_eq!(&*c.name, "a_3");
    }

    #[test]
    fn a_copy_goes_where_the_sorted_list_has_it_or_after_its_case() {
        let l = list(&["a", "a0", "b"]);
        assert_eq!(insert_position(&l, "a_2"), 2);
        // not sorted (a server's order): right after the case it is a copy of
        let l = list(&["z", "a", "m"]);
        assert_eq!(insert_position(&l, "a_2"), 2);
        assert_eq!(insert_position(&l, "q"), 3);
    }
}
