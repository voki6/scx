// Written for solidcorex. Apache-2.0.
//! The case lab server as the native viewer talks to it (PF5868): a small versioned HTTP API
//! under `/api/v1/`. `version` names the API the server speaks, `cases` gives the case
//! scripts it holds, and `pin` gives its comparison of a case (the solidcore side is computed
//! on the server only: the viewer never contains solidcore).

use scx_lab::json::Json;

/// The server API this viewer speaks: its paths are under `/api/v1/`, and `GET
/// /api/v1/version` answers `{"api":1}`.
pub const API: i64 = 1;

/// The API's root under a server's root.
pub const ROOT: &str = "api/v1";

/// The largest case script taken from a server.
const MOST: usize = 1 << 20;

/// The most cases taken from a server, and the most bytes of script in all (the server
/// holds its list to the same: lab-view-server.py's `CASES_MOST` and `CASES_BYTES`).
const CASES_MOST: usize = 64;
const CASES_BYTES: usize = 4 << 20;

/// The largest answer read from a server's `version` or `cases` (the scripts' text escaped
/// in JSON, at most six bytes for one); a larger one is cut off and refused.
#[cfg(not(target_arch = "wasm32"))]
const TRANSFER_MOST: u64 = 32 << 20;

/// The longest case name (the server's too).
const NAME_MOST: usize = 64;

/// Whether `name` may name a case: letters, digits and underscores, at most 64 (it is also a
/// file name on the server and a part of an address).
#[must_use]
pub fn case_name_ok(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= NAME_MOST
        && name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

/// Checks the server's `version` answer.
///
/// # Errors
///
/// Where it is not the API version this viewer speaks: the server and the viewer are from
/// different publishes.
pub fn version_of(body: &str) -> Result<(), String> {
    let j = Json::parse(body.trim()).map_err(|_| "the server's version is not JSON".to_string())?;
    match j.get("api").and_then(Json::num) {
        Some(v) if v == API as f64 => Ok(()),
        Some(v) => Err(format!(
            "the server speaks case lab API {v}, this viewer speaks {API}: download the current viewer from the server's /download/ page"
        )),
        None => Err("the server named no API version".to_string()),
    }
}

/// The cases of the server's `cases` answer, by name, in its order. The answer is taken
/// whole or not at all (a viewer keeps the cases it has): this API's version, a list of at
/// most 64 cases and 4 MiB of script, each with a plain name (once), its script and that
/// script's mark ([`crate::pin::script_mark`], which the server checks each comparison's
/// script by).
///
/// # Errors
///
/// Where the answer is not such a list, naming what is wrong with it.
pub fn cases_of(body: &str) -> Result<Vec<(String, String)>, String> {
    let j =
        Json::parse(body.trim()).map_err(|_| "the server's case list is not JSON".to_string())?;
    match j.get("api").and_then(Json::num) {
        Some(v) if v == API as f64 => {}
        _ => {
            return Err(format!(
                "the server's case list is not case lab API {API}'s"
            ));
        }
    }
    let Some(list @ Json::Arr(_)) = j.get("cases") else {
        return Err("the server's answer has no case list".to_string());
    };
    let mut out: Vec<(String, String)> = Vec::new();
    let mut bytes = 0;
    for c in list.items() {
        if out.len() == CASES_MOST {
            return Err(format!("the server holds more than {CASES_MOST} cases"));
        }
        let name = c.get("name").and_then(Json::text).unwrap_or_default();
        let refused =
            |why: &str| format!("the server sent a case this viewer refuses: {name:?} ({why})");
        if !case_name_ok(name) {
            return Err(refused("not a plain name of at most 64"));
        }
        if out.iter().any(|(n, _)| n == name) {
            return Err(refused("named twice"));
        }
        let Some(script) = c.get("script").and_then(Json::text) else {
            return Err(refused("no script"));
        };
        if script.len() > MOST {
            return Err(refused("its script is over 1 MiB"));
        }
        if c.get("mark").and_then(Json::text) != Some(crate::pin::script_mark(script).as_str()) {
            return Err(refused("its mark is not its script's"));
        }
        bytes += script.len();
        if bytes > CASES_BYTES {
            return Err("the server's cases are over 4 MiB in all".to_string());
        }
        out.push((name.to_string(), script.to_string()));
    }
    if out.is_empty() {
        return Err("the server holds no cases".to_string());
    }
    Ok(out)
}

/// The test points files (PF5896) a server's case list carries: each case's optional
/// `points` text (at most 256 KiB), by the case's name. A case with none, or a list with no
/// such field (an older server), gives none: the viewer then has no points for it.
#[must_use]
pub fn points_of(body: &str) -> crate::PointsText {
    let Ok(j) = Json::parse(body.trim()) else {
        return crate::PointsText::new();
    };
    j.get("cases")
        .map_or_default(Json::items)
        .iter()
        .filter_map(|c| {
            let name = c.get("name").and_then(Json::text)?;
            let text = c.get("points").and_then(Json::text)?;
            (case_name_ok(name) && text.len() <= 256 << 10).then(|| (name.to_string(), text.into()))
        })
        .collect()
}

/// A server's root from the text naming it: its first line, trimmed, `https://` (or
/// `http://` too where `plain_http`: an override for a local server, never the default) and
/// plain URL characters only (it goes to curl as one argument; never a shell).
#[must_use]
pub fn server_of(text: &str, plain_http: bool) -> Option<String> {
    let line = text.lines().next()?.trim().trim_end_matches('/');
    let plain = line
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b".-:/_[]".contains(&b));
    (plain && (line.starts_with("https://") || (plain_http && line.starts_with("http://"))))
        .then(|| line.to_string())
}

/// The body of curl's output (`-w "\n%{http_code}"`): the server's answer where its status
/// is 200.
///
/// # Errors
///
/// The status and the server's reason, or that the server did not answer.
pub fn http_body(out: &str) -> Result<&str, String> {
    let (body, status) = out.rsplit_once('\n').unwrap_or(("", out));
    match status.trim() {
        "200" => Ok(body),
        "000" => Err("the lab server did not answer (is the tailnet up?)".to_string()),
        s => Err(format!("the lab server: {s} {}", body.trim())),
    }
}

#[cfg(not(target_arch = "wasm32"))]
mod native {
    use std::sync::Mutex;

    /// The server connected to from the viewer's window, if any.
    static CONNECTED: Mutex<Option<String>> = Mutex::new(None);

    /// The server the viewer starts with: `SCX_LAB_SERVER` (which may name a plain-HTTP
    /// server, for a local one), else the first line of `server.txt` beside the program, else
    /// the one the program was built with (`SCX_LAB_DEFAULT_SERVER` at build time: the lab's
    /// own server, on the tailnet). These two must be HTTPS.
    #[must_use]
    pub fn default_server() -> Option<String> {
        if let Ok(named) = std::env::var("SCX_LAB_SERVER") {
            return super::server_of(&named, true);
        }
        let beside = std::env::current_exe()
            .ok()
            .and_then(|exe| std::fs::read_to_string(exe.parent()?.join("server.txt")).ok());
        if let Some(named) = beside {
            return super::server_of(&named, false);
        }
        option_env!("SCX_LAB_DEFAULT_SERVER").and_then(|s| super::server_of(s, false))
    }

    /// The server the solidcore side is asked of: the one connected to, else the default.
    #[must_use]
    pub fn current() -> Option<String> {
        CONNECTED
            .lock()
            .ok()
            .and_then(|c| c.clone())
            .or_else(default_server)
    }

    /// Records the server connected to (`None`: back to the default).
    pub fn set_connected(root: Option<String>) {
        if let Ok(mut c) = CONNECTED.lock() {
            *c = root;
        }
    }

    /// curl for `url`: no local curl config (`-q`, first), the address as it is, at most
    /// `seconds` and an answer of at most `most` bytes (where the server says its size
    /// first; the reader bounds it too), the status on a last line; on Windows without a
    /// console window of its own.
    #[must_use]
    pub fn curl(url: &str, seconds: u32, most: u64) -> std::process::Command {
        let mut curl = std::process::Command::new("curl");
        // `-q` (no curlrc) only counts as the first argument
        curl.arg("-q");
        with_curl_options(curl, url, seconds, most)
    }

    /// `curl`'s common options, then `-- url`, added to a curl command (after its own,
    /// `-q` first).
    fn with_curl_options(
        mut curl: std::process::Command,
        url: &str,
        seconds: u32,
        most: u64,
    ) -> std::process::Command {
        curl.args(["--globoff", "-sS", "--max-time"])
            .arg(seconds.to_string())
            .arg("--max-filesize")
            .arg(most.to_string())
            .args(["-w", "\n%{http_code}", "--"])
            .arg(url);
        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt as _;
            // CREATE_NO_WINDOW
            curl.creation_flags(0x0800_0000);
        }
        curl
    }

    /// `GET root/api/v1/path`: the body of a 200 answer, of at most [`super::TRANSFER_MOST`]
    /// bytes (read up to one more and refused there, curl stopped).
    fn get(root: &str, path: &str) -> Result<String, String> {
        send(root, path, None)
    }

    /// `root/api/v1/path`, a `POST` of `body` (JSON) where there is one, else a `GET`: the
    /// body of a 200 answer, of at most [`super::TRANSFER_MOST`] bytes (read up to one more
    /// and refused there, curl stopped).
    ///
    /// # Errors
    ///
    /// Where curl fails, the server refuses (its status and reason) or the answer is too big.
    pub fn send(root: &str, path: &str, body: Option<String>) -> Result<String, String> {
        use std::io::{Read as _, Write as _};
        use std::process::Stdio;
        let most = super::TRANSFER_MOST;
        let url = format!("{root}/{}/{path}", super::ROOT);
        // the POST's options ahead of curl's own, which end in `-- url`
        let mut cmd = if body.is_some() {
            let mut post = std::process::Command::new("curl");
            post.args([
                "-q",
                "-H",
                "Content-Type: application/json",
                "--data-binary",
                "@-",
            ]);
            with_curl_options(post, &url, 60, most)
        } else {
            curl(&url, 60, most)
        };
        let mut child = cmd
            .stdin(if body.is_some() {
                Stdio::piped()
            } else {
                Stdio::null()
            })
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("curl did not start: {e}"))?;
        // the body written from a thread of its own, so a server answering early never
        // leaves curl and the viewer waiting on each other
        let writer = child.stdin.take().zip(body).map(|(mut i, b)| {
            std::thread::spawn(move || {
                let _ = i.write_all(b.as_bytes());
            })
        });
        // curl's errors: the first 64 KiB kept, the rest read and dropped (never a full pipe)
        let err = child.stderr.take().map(|mut e| {
            std::thread::spawn(move || {
                let mut kept = Vec::new();
                let _ = (&mut e).take(1 << 16).read_to_end(&mut kept);
                let _ = std::io::copy(&mut e, &mut std::io::sink());
                kept
            })
        });
        let mut out = Vec::new();
        // the answer, its status line (`\n` and three digits) and one byte more
        if let Some(o) = child.stdout.take() {
            let _ = o.take(most + 5).read_to_end(&mut out);
        }
        let over = out.len() as u64 > most + 4;
        if over {
            let _ = child.kill();
        }
        let status = child.wait().map_err(|e| format!("curl: {e}"))?;
        if let Some(w) = writer {
            let _ = w.join();
        }
        let err = err.and_then(|t| t.join().ok()).unwrap_or_default();
        if over {
            return Err(format!(
                "the server's {path} answer is over {} MiB: refused",
                most >> 20
            ));
        }
        if !status.success() {
            return Err(format!(
                "curl exit {:?}: {}",
                status.code(),
                String::from_utf8_lossy(&err).trim()
            ));
        }
        super::http_body(&String::from_utf8_lossy(&out)).map(str::to_string)
    }

    /// Connects to the server at `root`: checks the API version it speaks and takes the cases
    /// it holds ([`super::cases_of`]: all of them or none), with their test points where it has them.
    ///
    /// # Errors
    ///
    /// Where the server does not answer, speaks another API version or sends no case list
    /// this viewer takes.
    pub fn connect(root: &str) -> Result<(Vec<crate::Offered>, crate::PointsText), String> {
        super::version_of(&get(root, "version")?)?;
        let body = get(root, "cases")?;
        let cases = super::cases_of(&body)?;
        Ok((
            cases
                .into_iter()
                .map(|(n, s)| (n.into(), s.into()))
                .collect(),
            super::points_of(&body),
        ))
    }
}

#[cfg(not(target_arch = "wasm32"))]
pub use native::{connect, curl, current, default_server, send, set_connected};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_server_of_another_api_version_is_refused_by_name() {
        assert!(version_of("{\"api\":1}").is_ok());
        assert!(version_of("{\"api\":2}").is_err_and(|e| e.contains("API 2")));
        assert!(version_of("{}").is_err());
        assert!(version_of("<html>").is_err());
    }

    /// A case list of `(name, script, mark)`, at `api`.
    fn listed(api: i64, cases: &[(&str, &str, &str)]) -> String {
        let cases: Vec<Json> = cases
            .iter()
            .map(|&(n, s, m)| {
                Json::obj()
                    .with("name", n)
                    .with("script", s)
                    .with("mark", m)
            })
            .collect();
        Json::obj()
            .with("api", api)
            .with("cases", Json::Arr(cases))
            .line()
    }

    #[test]
    fn a_servers_test_points_come_with_its_cases_where_it_has_them() {
        let list = |points: Option<&str>| {
            let mut a = Json::obj().with("name", "a").with("script", "x");
            if let Some(p) = points {
                a = a.with("points", p);
            }
            let b = Json::obj().with("name", "b").with("script", "y");
            Json::obj()
                .with("api", 1_i64)
                .with("cases", Json::Arr(vec![a, b]))
                .line()
        };
        let got = points_of(&list(Some("points 1\n")));
        assert_eq!(got.len(), 1);
        assert_eq!(got.get("a").map(|t| &**t), Some("points 1\n"));
        // an older server (no field), a field too big and a case with a bad name give none
        assert!(points_of(&list(None)).is_empty());
        assert!(points_of(&list(Some(&"x".repeat((256 << 10) + 1)))).is_empty());
        assert!(points_of("<html>").is_empty());
    }

    #[test]
    fn a_servers_cases_are_taken_whole_or_not_at_all() {
        use crate::pin::script_mark;
        let (x, e) = (script_mark("x\n"), script_mark(""));
        assert_eq!(
            cases_of(&listed(1, &[("box_case", "x\n", &x), ("b2", "", &e)])),
            Ok(vec![
                ("box_case".to_string(), "x\n".to_string()),
                ("b2".to_string(), String::new())
            ])
        );
        // each refusal names its case; the list is refused whole
        let refused = |l: &str, why: &str| {
            let got = cases_of(l);
            assert!(got.as_ref().is_err_and(|e| e.contains(why)), "{l}: {got:?}");
        };
        refused(&listed(1, &[("../x", "", &e)]), "plain name");
        refused(&listed(1, &[(&"a".repeat(65), "", &e)]), "plain name");
        assert!(cases_of(&listed(1, &[(&"a".repeat(64), "", &e)])).is_ok());
        refused(&listed(1, &[("a", "", &e), ("a", "", &e)]), "named twice");
        refused(&listed(1, &[("a", "x\n", &e)]), "mark");
        refused(&listed(1, &[("a", "x\n", "")]), "mark");
        refused(&listed(2, &[("a", "", &e)]), "API 1");
        refused(
            r#"{"api":1,"cases":[{"name":"a","mark":"0"}]}"#,
            "no script",
        );
        refused(r#"{"api":1,"cases":{}}"#, "no case list");
        refused(&listed(1, &[]), "no cases");
        refused("{}", "API 1");
        // at most 64 cases and 4 MiB of script in all
        let many: Vec<String> = (0..65).map(|i| format!("c{i}")).collect();
        let list: Vec<(&str, &str, &str)> =
            many.iter().map(|n| (n.as_str(), "", e.as_str())).collect();
        refused(&listed(1, &list), "more than 64");
        assert!(cases_of(&listed(1, &list[..64])).is_ok());
        let big = "x".repeat(1 << 20);
        let m = script_mark(&big);
        let five: Vec<String> = (0..5).map(|i| format!("b{i}")).collect();
        let list: Vec<(&str, &str, &str)> = five
            .iter()
            .map(|n| (n.as_str(), big.as_str(), m.as_str()))
            .collect();
        refused(&listed(1, &list), "over 4 MiB");
        assert!(cases_of(&listed(1, &list[..4])).is_ok());
        let over = "x".repeat((1 << 20) + 1);
        refused(
            &listed(1, &[("a", &over, &script_mark(&over))]),
            "over 1 MiB",
        );
    }

    #[test]
    fn a_server_is_named_plainly_and_https_unless_overridden() {
        assert_eq!(
            server_of("https://lab.example:8444/\r\nmore", false).as_deref(),
            Some("https://lab.example:8444")
        );
        assert_eq!(server_of("lab.example:8444", true), None);
        assert_eq!(server_of("https://x/ ; rm", true), None);
        assert_eq!(server_of("http://127.0.0.1:8080", false), None);
        assert_eq!(
            server_of("http://127.0.0.1:8080", true).as_deref(),
            Some("http://127.0.0.1:8080")
        );
    }

    #[test]
    fn curls_answer_reads_its_status() {
        assert_eq!(http_body("{}\n200"), Ok("{}"));
        assert!(http_body("\n000").is_err_and(|e| e.contains("did not answer")));
        assert_eq!(
            http_body("no\n404").err().as_deref(),
            Some("the lab server: 404 no")
        );
    }
}
