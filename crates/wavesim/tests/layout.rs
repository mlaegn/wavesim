//! The rule the folders of `src/` follow: `ocean/` and `pool/` use the shared files and never each
//! other, and the shared files use neither. `lib.rs` names both to export them, `main.rs` to run
//! them.

use std::fs;
use std::path::{Path, PathBuf};

/// The `.rs` files in `dir`, and in its folders if `deep`.
fn sources(dir: &Path, deep: bool) -> Vec<PathBuf> {
    let mut files = Vec::new();
    for entry in fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() && deep {
            files.extend(sources(&path, deep));
        } else if path.extension().is_some_and(|e| e == "rs") {
            files.push(path);
        }
    }
    files
}

/// The names that follow `from` in `text`: one, or the outermost of a `{...}` list.
fn names(text: &str, from: &str) -> Vec<String> {
    let word = |s: &str| -> String {
        s.trim_start()
            .chars()
            .take_while(|c| c.is_alphanumeric() || *c == '_')
            .collect()
    };
    let mut found = Vec::new();
    for (at, _) in text.match_indices(from) {
        let rest = &text[at + from.len()..];
        let Some(list) = rest.strip_prefix('{') else {
            found.push(word(rest));
            continue;
        };
        let (mut depth, mut start) = (0, 0);
        for (i, c) in list.char_indices() {
            match c {
                ',' if depth == 0 => {
                    found.push(word(&list[start..i]));
                    start = i + 1;
                }
                '{' => depth += 1,
                '}' if depth == 0 => {
                    found.push(word(&list[start..i]));
                    break;
                }
                '}' => depth -= 1,
                _ => {}
            }
        }
    }
    found.retain(|n| !n.is_empty());
    found
}

/// The code of `path`, without its comments.
fn code(path: &Path) -> String {
    let text = fs::read_to_string(path).unwrap();
    text.lines()
        .map(|l| l.split("//").next().unwrap_or(""))
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn ocean_and_pool_use_the_shared_files_and_never_each_other() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    // Each folder by its name, and by what lib.rs exports from it.
    let lib = code(&src.join("lib.rs"));
    let belongs = |folder: &str| {
        let mut all = names(&lib, &format!("pub use {folder}::"));
        // `run` is both a shared file and the ocean's function of that name.
        all.retain(|name| !src.join(format!("{name}.rs")).exists());
        all.push(folder.to_string());
        all
    };
    let (ocean, pool) = (belongs("ocean"), belongs("pool"));
    assert!(ocean.contains(&"RunOptions".to_string()), "{ocean:?}");

    let refuse = |files: Vec<PathBuf>, banned: &[String]| {
        assert!(!files.is_empty());
        for file in files {
            let code = code(&file);
            for name in names(&code, "crate::")
                .iter()
                .chain(&names(&code, "super::"))
            {
                assert!(!banned.contains(name), "{} uses {name}", file.display());
            }
        }
    };
    refuse(sources(&src.join("ocean"), true), &pool);
    refuse(sources(&src.join("pool"), true), &ocean);
    let shared = sources(&src, false)
        .into_iter()
        .filter(|p| !p.ends_with("lib.rs") && !p.ends_with("main.rs"))
        .collect();
    refuse(shared, &[ocean, pool].concat());
}

#[test]
fn names_are_read_from_a_path_and_from_a_list() {
    let text =
        "use crate::run::Stage;\nuse crate::{Error, ocean::{Plan, plan}, setup};\ncrate::pool::x()";
    assert_eq!(
        names(text, "crate::"),
        ["run", "Error", "ocean", "setup", "pool"]
    );
}
