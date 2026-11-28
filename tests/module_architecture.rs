//! **The crate's module architecture, checked on every `cargo test`.** The rules are those of
//! `doc/devel/ng/arch/module_layout.md`, section "What the tests enforce", which says why each holds:
//!
//! - the graph of top-level modules has no cycle, apart from those listed in [`ALLOWED_CYCLES`];
//! - no module imports one that [`FORBIDDEN_IMPORTS`] keeps it from;
//! - each module in [`ONLY_IMPORTS`] imports nothing from the crate beyond what it lists.
//!
//! **How the imports are found.** The test reads `src/` itself, from `src/lib.rs` down through every
//! `mod` declaration, as the compiler does. In each file it blanks comments, string and character
//! literals, and every item marked `#[cfg(test)]` — the rules are about the code that ships, and a
//! test may borrow a fixture from anywhere. What is left it scans for two things: every `use`
//! declaration, its braces expanded, and every path written in the code that starts at `crate`,
//! `super`, `self`, a child module or a module a glob import brought in, such as
//! `crate::cli::parsers::WIDEST_LOCUS_SPAN_BP` written inline. A path is resolved to the module
//! that holds the item, and when that module only re-exports the name (`pub use`), to the module it
//! came from as well, so an import cannot slip past a rule by going through a re-export.
//!
//! It does not parse Rust: a path built inside a macro from pieces (`$m::x`) is not seen, and
//! `#[path]` attributes are refused rather than followed. Both are absent from the tree today.
//!
//! When a rule breaks, the message names each offending import with its file and line. To look at
//! the whole graph: `cargo test --test module_architecture -- --ignored --nocapture`.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::Path;
use std::sync::OnceLock;

/// Sets of top-level modules allowed to form a cycle, each with the reason. A set must be exactly a
/// strongly connected group of the graph: a third module joining it fails the test, and so does an
/// entry whose cycle has gone, so that the list never outlives what it excuses.
const ALLOWED_CYCLES: &[(&[&str], &str)] = &[
    (
        &["neighbour_evidence", "vcf"],
        "kept on purpose in phase 1 of the code-quality program (2026-11): refinement re-calls \
         from the VCF records it is handed and writes its phase into them",
    ),
    (
        &["cli", "run"],
        "KNOWN VIOLATION, not a design choice (found 2026-11-28): src/run/edge_deletion_gathering.rs \
         and src/run/report.rs read crate::cli::parsers::WIDEST_LOCUS_SPAN_BP; remove this entry \
         once that constant lives below cli",
    ),
];

/// A module (and everything inside it) that must not import another (or anything inside it).
struct ForbiddenImport {
    from: &'static str,
    to: &'static str,
}

/// The "X never imports Y" rules `module_layout.md` states.
const FORBIDDEN_IMPORTS: &[ForbiddenImport] = &[
    ForbiddenImport {
        from: "calling::genotype_prior",
        to: "calling::inference",
    },
    ForbiddenImport {
        from: "calling::likelihood",
        to: "calling::inference",
    },
    ForbiddenImport {
        from: "calling",
        to: "run",
    },
];

/// Modules that may import from the crate only the top-level modules listed beside them.
const ONLY_IMPORTS: &[(&str, &[&str])] = &[
    // Not a step, and knows none of the steps that call it; `bam` is the read vocabulary.
    ("alignment", &["bam", "float", "types"]),
    // A leaf: the reference's own contig table, built from the FASTA.
    ("reference_info", &["fasta"]),
    // The shared vocabulary stands alone.
    ("types", &[]),
];

// ---------------------------------------------------------------------
// The tests
// ---------------------------------------------------------------------

#[test]
fn the_module_graph_has_no_cycle_outside_the_allow_list() {
    let graph = the_crate().top_level_graph();
    let mut failures = String::new();

    let allowed: Vec<BTreeSet<&str>> = ALLOWED_CYCLES
        .iter()
        .map(|(members, _)| members.iter().copied().collect())
        .collect();
    let groups = strongly_connected_groups(&graph);
    for group in &groups {
        let names: BTreeSet<&str> = group.iter().map(String::as_str).collect();
        if !allowed.contains(&names) {
            let _ = writeln!(
                failures,
                "The modules {{{}}} import each other in a cycle, which no entry of \
                 ALLOWED_CYCLES covers. The imports that close it:",
                join(group)
            );
            failures.push_str(&describe_edges_within(&graph, group));
        }
    }
    for (members, _) in ALLOWED_CYCLES {
        let names: BTreeSet<String> = members.iter().map(|m| m.to_string()).collect();
        if !groups.contains(&names) {
            let _ = writeln!(
                failures,
                "ALLOWED_CYCLES lists {{{}}}, but those modules are no longer exactly one cycle \
                 of the graph: either the cycle is gone, and the entry should go with it, or more \
                 modules have joined it, as reported above.",
                members.join(", ")
            );
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}

#[test]
fn no_module_imports_what_the_layout_forbids() {
    let krate = the_crate();
    let mut failures = String::new();
    for rule in FORBIDDEN_IMPORTS {
        let from = split_path(rule.from);
        let to = split_path(rule.to);
        for module in [&from, &to] {
            assert!(
                krate.modules.contains(module),
                "FORBIDDEN_IMPORTS names `{}`, which is not a module of the crate",
                module.join("::")
            );
        }
        let offending: Vec<&Reference> = krate
            .references
            .iter()
            .filter(|r| r.from.starts_with(&from) && r.targets.iter().any(|t| t.starts_with(&to)))
            .collect();
        if !offending.is_empty() {
            let _ = writeln!(
                failures,
                "`{}` must import nothing from `{}` (module_layout.md, \"What the tests \
                 enforce\"), but:",
                rule.from, rule.to
            );
            for reference in offending {
                let _ = writeln!(failures, "  {}", reference.located());
            }
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}

#[test]
fn restricted_modules_import_only_what_they_are_allowed() {
    let krate = the_crate();
    let mut failures = String::new();
    for (module, may_import) in ONLY_IMPORTS {
        let from = split_path(module);
        assert!(
            krate.modules.contains(&from),
            "ONLY_IMPORTS names `{module}`, which is not a module of the crate"
        );
        let mut offending = Vec::new();
        for reference in krate
            .references
            .iter()
            .filter(|r| r.from.starts_with(&from))
        {
            for target in &reference.targets {
                let top = target[0].as_str();
                if top != from[0] && !may_import.contains(&top) {
                    offending.push(format!("{} (imports `{top}`)", reference.located()));
                }
            }
        }
        if !offending.is_empty() {
            let _ = writeln!(
                failures,
                "`{module}` may import only {{{}}} from the crate (module_layout.md, \"What the \
                 tests enforce\"), but:",
                may_import.join(", ")
            );
            for line in offending {
                let _ = writeln!(failures, "  {line}");
            }
        }
    }
    assert!(failures.is_empty(), "\n{failures}");
}

/// The scanner itself, on a small crate held in memory: each way of naming another module is seen,
/// and what is not code is not.
#[test]
fn the_scanner_sees_every_way_of_naming_a_module() {
    let files: BTreeMap<&str, &str> = BTreeMap::from([
        (
            "src/lib.rs",
            "pub mod a;\npub mod b;\npub mod c;\npub mod d;\npub use d::Reexported;\n",
        ),
        (
            "src/a/mod.rs",
            r#"//! Prose naming crate::d::Nothing is not an import.
mod inner;
mod nested {
    pub fn f() { super::super::d::g(); }
}
use crate::{b::{self, X}, c::Y as Z};
fn h() {
    let _ = "crate::d::NotThis";
    let _ = '"'; // a quote that is a character, not a string
    crate::d::inline();
}
#[cfg(test)]
mod tests {
    use crate::d::OnlyInTests;
}
#[cfg(test)]
fn test_only() { crate::d::alsoTestOnly(); }
"#,
        ),
        (
            "src/a/inner.rs",
            "use super::*;\nfn k() { b::thing(); crate::Reexported::new(); }\n",
        ),
        ("src/b.rs", ""),
        ("src/c.rs", ""),
        ("src/d.rs", "pub struct Reexported;\n"),
    ]);
    let krate = Crate::load(|path| files.get(path).map(|text| text.as_bytes().to_vec()));
    let mut seen: Vec<String> = krate
        .references
        .iter()
        .filter(|r| r.from.first().is_some_and(|m| m == "a"))
        .map(|r| {
            let targets: Vec<String> = r.targets.iter().map(|t| t.join("::")).collect();
            format!(
                "{}:{} {} -> {}",
                r.file,
                r.line,
                r.text,
                targets.join(" + ")
            )
        })
        .collect();
    seen.sort();
    assert_eq!(
        seen,
        [
            "src/a/inner.rs:1 super::* -> a",
            "src/a/inner.rs:2 b::thing -> b",
            "src/a/inner.rs:2 crate::Reexported::new -> d",
            "src/a/mod.rs:10 crate::d::inline -> d",
            "src/a/mod.rs:4 super::super::d::g -> d",
            "src/a/mod.rs:6 crate::b -> b",
            "src/a/mod.rs:6 crate::b::X -> b",
            "src/a/mod.rs:6 crate::c::Y -> c",
        ]
    );
}

/// Prints the top-level graph, each edge with its number of references. Run with `--ignored`.
#[test]
#[ignore = "prints the graph for a person to read; it checks nothing"]
fn print_the_module_graph() {
    let graph = the_crate().top_level_graph();
    let mut text = String::new();
    for (from, targets) in &graph {
        let edges: Vec<String> = targets
            .iter()
            .map(|(to, refs)| format!("{to}({})", refs.len()))
            .collect();
        let _ = writeln!(text, "{from} -> {}", edges.join(", "));
    }
    println!("{text}");
}

// ---------------------------------------------------------------------
// The crate as read from `src/`
// ---------------------------------------------------------------------

/// A module's path from the crate root; the root itself is empty.
type ModulePath = Vec<String>;

/// One place in shipping code that names an item of another module.
struct Reference {
    /// The module the code is in.
    from: ModulePath,
    /// The module that holds what the path names and, when that one re-exports it, the module it
    /// re-exports from, and so on. Never the crate root.
    targets: Vec<ModulePath>,
    file: String,
    line: usize,
    /// The path as resolved from where it is written, `::`-joined.
    text: String,
}

impl Reference {
    fn located(&self) -> String {
        format!("{}:{} `{}`", self.file, self.line, self.text)
    }
}

/// One name a `use` declaration brings into a module.
struct UseEntry {
    module: ModulePath,
    segments: Vec<String>,
    alias: Option<String>,
    glob: bool,
    file: usize,
    position: usize,
}

impl UseEntry {
    /// The name the entry binds; `None` for a glob.
    fn name(&self) -> Option<&str> {
        if self.glob {
            return None;
        }
        if let Some(alias) = &self.alias {
            return Some(alias);
        }
        let last = self.segments.last()?;
        if last == "self" {
            self.segments.iter().rev().nth(1).map(String::as_str)
        } else {
            Some(last)
        }
    }
}

struct SourceFile {
    /// The path from the crate's root directory, `src/...`.
    path: String,
    /// The text with comments, literals and test-only items blanked; same byte offsets.
    code: Vec<u8>,
    module: ModulePath,
    /// The inline `mod name { ... }` blocks: byte range of the braces, and the module.
    inline_modules: Vec<(usize, usize, ModulePath)>,
    /// The byte offset each line starts at.
    line_starts: Vec<usize>,
}

impl SourceFile {
    /// The module the code at `position` belongs to: the innermost inline module around it.
    fn module_at(&self, position: usize) -> &ModulePath {
        self.inline_modules
            .iter()
            .filter(|(open, close, _)| *open < position && position < *close)
            .max_by_key(|(_, _, module)| module.len())
            .map_or(&self.module, |(_, _, module)| module)
    }

    fn line_of(&self, position: usize) -> usize {
        self.line_starts.partition_point(|&start| start <= position)
    }
}

struct Crate {
    modules: BTreeSet<ModulePath>,
    references: Vec<Reference>,
}

/// The crate under test, read once and shared by the tests.
fn the_crate() -> &'static Crate {
    static CRATE: OnceLock<Crate> = OnceLock::new();
    CRATE.get_or_init(|| {
        let root = Path::new(env!("CARGO_MANIFEST_DIR"));
        Crate::load(|path| std::fs::read(root.join(path)).ok())
    })
}

impl Crate {
    /// Reads the library crate from `src/lib.rs`, fetching each file through `read`, which takes a
    /// path such as `src/a/mod.rs` and returns `None` when there is no such file.
    fn load(read: impl Fn(&str) -> Option<Vec<u8>>) -> Crate {
        let mut files = Vec::new();
        let mut modules = BTreeSet::new();
        load_module_file(&read, "src/lib.rs", Vec::new(), &mut files, &mut modules);

        let mut uses = Vec::new();
        for (index, file) in files.iter().enumerate() {
            uses.extend(use_entries(index, file));
        }
        let mut globs: BTreeMap<ModulePath, Vec<&UseEntry>> = BTreeMap::new();
        let mut named: BTreeMap<ModulePath, BTreeMap<&str, &UseEntry>> = BTreeMap::new();
        for entry in &uses {
            match entry.name() {
                None => globs.entry(entry.module.clone()).or_default().push(entry),
                Some(name) => {
                    named
                        .entry(entry.module.clone())
                        .or_default()
                        .entry(name)
                        .or_insert(entry);
                }
            }
        }
        let scope = Scope {
            modules: &modules,
            globs,
            named,
        };

        let mut references = Vec::new();
        for entry in &uses {
            let file = &files[entry.file];
            let segments = if entry.glob {
                entry.segments.clone()
            } else {
                // `use a::b::{self}` names module `a::b`.
                let mut s = entry.segments.clone();
                if s.last().is_some_and(|l| l == "self") {
                    s.pop();
                }
                s
            };
            let mut text_segments = segments.clone();
            if entry.glob {
                text_segments.push("*".to_string());
            }
            if let Some(absolute) = scope.absolute(&entry.module, &segments, 0) {
                references.push(Reference {
                    from: entry.module.clone(),
                    targets: scope.locate(&absolute, 0),
                    file: file.path.clone(),
                    line: file.line_of(entry.position),
                    text: text_segments.join("::"),
                });
            }
        }
        for file in &files {
            references.extend(inline_path_references(file, &scope));
        }
        references.retain(|r| !r.targets.is_empty());
        Crate {
            modules,
            references,
        }
    }

    /// For each top-level module, the other top-level modules it references, with the references.
    fn top_level_graph(&self) -> BTreeMap<String, BTreeMap<String, Vec<&Reference>>> {
        let mut graph: BTreeMap<String, BTreeMap<String, Vec<&Reference>>> = BTreeMap::new();
        for reference in &self.references {
            let Some(from) = reference.from.first() else {
                continue; // code in `lib.rs` itself
            };
            let mut targets: BTreeSet<&String> = BTreeSet::new();
            for target in &reference.targets {
                if &target[0] != from {
                    targets.insert(&target[0]);
                }
            }
            for to in targets {
                graph
                    .entry(from.clone())
                    .or_default()
                    .entry(to.clone())
                    .or_default()
                    .push(reference);
            }
        }
        graph
    }
}

/// Reads the file at `path` as module `module`, then each module it declares.
fn load_module_file(
    read: &impl Fn(&str) -> Option<Vec<u8>>,
    path: &str,
    module: ModulePath,
    files: &mut Vec<SourceFile>,
    modules: &mut BTreeSet<ModulePath>,
) {
    let text = read(path).unwrap_or_else(|| panic!("cannot read {path}"));
    let mut code = blank_comments_and_literals(&text);
    blank_test_only_items(&mut code);
    assert!(
        find(&code, b"#[path", 0).is_none(),
        "{path} uses a #[path] attribute, which this test does not follow; teach it to"
    );
    modules.insert(module.clone());

    // The directory a `mod name;` in this file looks in.
    let directory = match path.rsplit_once('/') {
        Some((dir, "mod.rs" | "lib.rs" | "main.rs")) => dir.to_string(),
        Some(_) => path.trim_end_matches(".rs").to_string(),
        None => unreachable!("every path starts with src/"),
    };

    let mut inline_modules = Vec::new();
    let mut declared = Vec::new();
    for (position, name, name_end) in keyword_followed_by_ident(&code, b"mod") {
        let after = skip_whitespace(&code, name_end);
        match code.get(after) {
            Some(b'{') => {
                let close = matching_close(&code, after);
                inline_modules.push((after, close, name));
            }
            Some(b';') => declared.push((position, name)),
            _ => {}
        }
    }
    // Give each inline module its full path: the inline modules around it, innermost last.
    let ranges: Vec<(usize, usize)> = inline_modules.iter().map(|(o, c, _)| (*o, *c)).collect();
    let names: Vec<String> = inline_modules.iter().map(|(_, _, n)| n.clone()).collect();
    let enclosing = |position: usize| -> Vec<String> {
        let mut around: Vec<(usize, &String)> = ranges
            .iter()
            .zip(&names)
            .filter(|((open, close), _)| *open < position && position < *close)
            .map(|((open, _), name)| (*open, name))
            .collect();
        around.sort();
        around.into_iter().map(|(_, n)| n.clone()).collect()
    };
    let inline_modules: Vec<(usize, usize, ModulePath)> = inline_modules
        .iter()
        .map(|(open, close, name)| {
            let mut full = module.clone();
            full.extend(enclosing(*open));
            full.push(name.clone());
            (*open, *close, full)
        })
        .collect();
    for (_, _, inline) in &inline_modules {
        modules.insert(inline.clone());
    }

    let line_starts = std::iter::once(0)
        .chain(
            code.iter()
                .enumerate()
                .filter(|(_, b)| **b == b'\n')
                .map(|(k, _)| k + 1),
        )
        .collect();
    files.push(SourceFile {
        path: path.to_string(),
        line_starts,
        code,
        module: module.clone(),
        inline_modules,
    });

    for (position, name) in declared {
        let inside = enclosing(position);
        let mut dir = directory.clone();
        for step in &inside {
            dir = format!("{dir}/{step}");
        }
        let file_path = format!("{dir}/{name}.rs");
        let folder_path = format!("{dir}/{name}/mod.rs");
        let child_path = if read(&file_path).is_some() {
            file_path
        } else if read(&folder_path).is_some() {
            folder_path
        } else {
            panic!("{path} declares `mod {name};` but neither {file_path} nor {folder_path} exists")
        };
        let mut child = module.clone();
        child.extend(inside);
        child.push(name);
        load_module_file(read, &child_path, child, files, modules);
    }
}

/// What a name means inside a module: the crate's modules and every module's `use` entries.
struct Scope<'a> {
    modules: &'a BTreeSet<ModulePath>,
    /// Each module's glob imports, `use path::*`.
    globs: BTreeMap<ModulePath, Vec<&'a UseEntry>>,
    /// Each module's other `use` entries, by the name each binds.
    named: BTreeMap<ModulePath, BTreeMap<&'a str, &'a UseEntry>>,
}

impl Scope<'_> {
    /// `segments`, written in `module`, as a path from the crate root; `None` when it starts
    /// outside the crate (`std`, a dependency, a type's associated item).
    fn absolute(
        &self,
        module: &ModulePath,
        segments: &[String],
        depth: u32,
    ) -> Option<Vec<String>> {
        if depth > 16 {
            return None;
        }
        let head = segments.first()?;
        let (mut base, rest) = match head.as_str() {
            "crate" | "$crate" => (Vec::new(), &segments[1..]),
            "self" | "super" => {
                let mut base = module.clone();
                let mut rest = segments;
                while let Some(first) = rest.first() {
                    match first.as_str() {
                        "self" => {}
                        "super" => {
                            base.pop()?;
                        }
                        _ => break,
                    }
                    rest = &rest[1..];
                }
                (base, rest)
            }
            name => (self.resolve_name(module, name, depth)?, &segments[1..]),
        };
        base.extend(rest.iter().cloned());
        Some(base)
    }

    /// A bare `name` used in `module`: a child module, a name a `use` there binds, or a child of a
    /// module a glob there imports.
    fn resolve_name(&self, module: &ModulePath, name: &str, depth: u32) -> Option<Vec<String>> {
        let mut child = module.clone();
        child.push(name.to_string());
        if self.modules.contains(&child) {
            return Some(child);
        }
        if let Some(entry) = self.entry_named(module, name) {
            let mut segments = entry.segments.clone();
            if segments.last().is_some_and(|l| l == "self") {
                segments.pop();
            }
            return self.absolute(module, &segments, depth + 1);
        }
        self.glob_provided(module, name, depth)
    }

    fn entry_named(&self, module: &ModulePath, name: &str) -> Option<&UseEntry> {
        self.named.get(module)?.get(name).copied()
    }

    /// `name` as a glob in `module` brings it in: a child module of the glob's source, or a name a
    /// `use` there binds.
    fn glob_provided(&self, module: &ModulePath, name: &str, depth: u32) -> Option<Vec<String>> {
        if depth > 16 {
            return None;
        }
        for glob in self.globs.get(module).into_iter().flatten() {
            let Some(source) = self.absolute(module, &glob.segments, depth + 1) else {
                continue;
            };
            let mut child = source.clone();
            child.push(name.to_string());
            if self.modules.contains(&child) {
                return Some(child);
            }
            if let Some(entry) = self.entry_named(&source, name) {
                let mut segments = entry.segments.clone();
                if segments.last().is_some_and(|l| l == "self") {
                    segments.pop();
                }
                return self.absolute(&source, &segments, depth + 1);
            }
        }
        None
    }

    /// The modules behind the crate path `absolute`: the deepest module it passes through, then,
    /// when the next name there is a re-export, the modules behind what it re-exports.
    fn locate(&self, absolute: &[String], depth: u32) -> Vec<ModulePath> {
        let depth_in_tree = (0..=absolute.len())
            .rev()
            .find(|&k| self.modules.contains(&absolute[..k].to_vec()))
            .unwrap_or(0);
        let module = absolute[..depth_in_tree].to_vec();
        let mut found = Vec::new();
        if !module.is_empty() {
            found.push(module.clone());
        }
        if depth < 16
            && let Some(name) = absolute.get(depth_in_tree)
            && let Some(entry) = self.entry_named(&module, name)
            && let Some(mut target) = self.absolute(&module, &entry.segments, 0)
        {
            if target.last().is_some_and(|l| l == "self") {
                target.pop();
            }
            target.extend(absolute[depth_in_tree + 1..].iter().cloned());
            for further in self.locate(&target, depth + 1) {
                if !found.contains(&further) {
                    found.push(further);
                }
            }
        }
        found
    }
}

/// Every `use` declaration in `file`, one entry per name it binds.
fn use_entries(file_index: usize, file: &SourceFile) -> Vec<UseEntry> {
    let mut entries = Vec::new();
    for (position, end) in use_declarations(&file.code) {
        let tokens = use_tokens(&file.code[position + 3..end]);
        if tokens.first().is_some_and(|t| t == "::") {
            continue; // `use ::name`, an external crate
        }
        let mut parsed = Vec::new();
        let mut cursor = 0;
        let parsed_whole =
            parse_use_tree(&tokens, &mut cursor, Vec::new(), &mut parsed) && cursor == tokens.len();
        assert!(
            parsed_whole,
            "{}:{}: cannot read this `use` declaration; teach the test its form",
            file.path,
            file.line_of(position)
        );
        let module = file.module_at(position).clone();
        for (segments, alias, glob) in parsed {
            entries.push(UseEntry {
                module: module.clone(),
                segments,
                alias,
                glob,
                file: file_index,
                position,
            });
        }
    }
    entries
}

/// The `(start, end)` of each `use` declaration: from the keyword to its `;`.
fn use_declarations(code: &[u8]) -> Vec<(usize, usize)> {
    let mut found = Vec::new();
    let mut from = 0;
    while let Some(position) = find_keyword(code, b"use", from) {
        let after = skip_whitespace(code, position + 3);
        // `impl Trait + use<'a>` is precise capturing, not a declaration.
        if code.get(after) == Some(&b'<') {
            from = position + 3;
            continue;
        }
        let mut depth = 0;
        let mut end = after;
        while end < code.len() {
            match code[end] {
                b'{' => depth += 1,
                b'}' => depth -= 1,
                b';' if depth == 0 => break,
                _ => {}
            }
            end += 1;
        }
        found.push((position, end));
        from = end;
    }
    found
}

/// The tokens of a `use` tree: names, `::`, braces, commas, `*` and `as`.
fn use_tokens(tree: &[u8]) -> Vec<String> {
    let mut tokens = Vec::new();
    let mut i = 0;
    while i < tree.len() {
        let c = tree[i];
        if c.is_ascii_whitespace() {
            i += 1;
        } else if tree[i..].starts_with(b"::") {
            tokens.push("::".to_string());
            i += 2;
        } else if matches!(c, b'{' | b'}' | b',' | b'*') {
            tokens.push((c as char).to_string());
            i += 1;
        } else if is_identifier_byte(c) || c == b'$' {
            let start = i;
            i += 1;
            while i < tree.len() && is_identifier_byte(tree[i]) {
                i += 1;
            }
            let word = String::from_utf8_lossy(&tree[start..i]).into_owned();
            tokens.push(word.strip_prefix("r#").unwrap_or(&word).to_string());
        } else if tree[i..].starts_with(b"r#") {
            i += 2;
        } else {
            tokens.push((c as char).to_string());
            i += 1;
        }
    }
    tokens
}

/// Parses one use tree at `tokens[*cursor..]` under `prefix`, pushing `(segments, alias, glob)` for
/// each name it binds. Returns `false` on a form it does not know.
fn parse_use_tree(
    tokens: &[String],
    cursor: &mut usize,
    prefix: Vec<String>,
    out: &mut Vec<(Vec<String>, Option<String>, bool)>,
) -> bool {
    let Some(token) = tokens.get(*cursor) else {
        return false;
    };
    match token.as_str() {
        "*" => {
            *cursor += 1;
            out.push((prefix, None, true));
            true
        }
        "{" => {
            *cursor += 1;
            loop {
                match tokens.get(*cursor).map(String::as_str) {
                    Some("}") => {
                        *cursor += 1;
                        return true;
                    }
                    Some(_) => {
                        if !parse_use_tree(tokens, cursor, prefix.clone(), out) {
                            return false;
                        }
                        if tokens.get(*cursor).map(String::as_str) == Some(",") {
                            *cursor += 1;
                        }
                    }
                    None => return false,
                }
            }
        }
        name if name.starts_with(|c: char| c.is_alphabetic() || c == '_' || c == '$') => {
            *cursor += 1;
            let mut path = prefix;
            path.push(name.to_string());
            match tokens.get(*cursor).map(String::as_str) {
                Some("::") => {
                    *cursor += 1;
                    parse_use_tree(tokens, cursor, path, out)
                }
                Some("as") => {
                    *cursor += 1;
                    let Some(alias) = tokens.get(*cursor) else {
                        return false;
                    };
                    *cursor += 1;
                    out.push((path, Some(alias.clone()), false));
                    true
                }
                _ => {
                    out.push((path, None, false));
                    true
                }
            }
        }
        _ => false,
    }
}

/// The paths written in code (not in `use` declarations) that lead into the crate.
fn inline_path_references(file: &SourceFile, scope: &Scope) -> Vec<Reference> {
    let mut code = file.code.clone();
    for (start, end) in use_declarations(&file.code) {
        blank(&mut code, start, end);
    }
    let mut references = Vec::new();
    let mut i = 0;
    while i < code.len() {
        let c = code[i];
        let starts_word = (is_identifier_byte(c) && !c.is_ascii_digit()) || c == b'$';
        let after_word = i > 0 && (is_identifier_byte(code[i - 1]) || code[i - 1] == b'$');
        if !starts_word || after_word {
            i += 1;
            continue;
        }
        let preceded_by_path = {
            let mut k = i;
            while k > 0 && code[k - 1].is_ascii_whitespace() {
                k -= 1;
            }
            k >= 2 && &code[k - 2..k] == b"::"
        };
        let (segments, end) = read_path(&code, i);
        if preceded_by_path || segments.len() < 2 {
            i = end.max(i + 1);
            continue;
        }
        let head = segments[0].as_str();
        // A module's name is snake case; `Type::item` and `Enum::Variant` are not module paths.
        if head.starts_with(|c: char| c.is_ascii_uppercase()) {
            i = end;
            continue;
        }
        let module = file.module_at(i);
        let leads_into_crate = matches!(head, "crate" | "$crate" | "self" | "super") || {
            let mut child = module.clone();
            child.push(head.to_string());
            scope.modules.contains(&child) || scope.glob_provided(module, head, 0).is_some()
        };
        if leads_into_crate && let Some(absolute) = scope.absolute(module, &segments, 0) {
            references.push(Reference {
                from: module.clone(),
                targets: scope.locate(&absolute, 0),
                file: file.path.clone(),
                line: file.line_of(i),
                text: segments.join("::"),
            });
        }
        i = end;
    }
    references
}

/// The `a::b::c` path starting at `start`, and where it ends. Stops before a `::<` or `::{`.
fn read_path(code: &[u8], start: usize) -> (Vec<String>, usize) {
    let mut segments = Vec::new();
    let mut i = start;
    loop {
        let word_start = i;
        if code.get(i) == Some(&b'$') {
            i += 1;
        }
        while i < code.len() && is_identifier_byte(code[i]) {
            i += 1;
        }
        if i == word_start {
            break;
        }
        segments.push(String::from_utf8_lossy(&code[word_start..i]).into_owned());
        let next = skip_whitespace(code, i);
        if !code[next..].starts_with(b"::") {
            break;
        }
        let after = skip_whitespace(code, next + 2);
        if !code
            .get(after)
            .is_some_and(|&b| is_identifier_byte(b) || b == b'$')
        {
            break;
        }
        i = after;
    }
    (segments, i)
}

// ---------------------------------------------------------------------
// Blanking what is not shipping code
// ---------------------------------------------------------------------

/// `source` with every comment, string literal and character literal replaced by spaces, newlines
/// kept, so that byte offsets and line numbers stay those of the file.
fn blank_comments_and_literals(source: &[u8]) -> Vec<u8> {
    let mut out = source.to_vec();
    let n = source.len();
    let mut i = 0;
    while i < n {
        let c = source[i];
        let after_word = i > 0 && is_identifier_byte(source[i - 1]);
        if source[i..].starts_with(b"//") {
            let end = find(source, b"\n", i).unwrap_or(n);
            blank(&mut out, i, end);
            i = end;
            continue;
        }
        if source[i..].starts_with(b"/*") {
            let mut depth = 0;
            let mut j = i;
            while j < n {
                if source[j..].starts_with(b"/*") {
                    depth += 1;
                    j += 2;
                } else if source[j..].starts_with(b"*/") {
                    depth -= 1;
                    j += 2;
                    if depth == 0 {
                        break;
                    }
                } else {
                    j += 1;
                }
            }
            blank(&mut out, i, j);
            i = j;
            continue;
        }
        if !after_word {
            // Raw strings: r"..", r#".."#, br"..", cr"..".
            let prefix = match (c, source.get(i + 1)) {
                (b'r', _) => Some(1),
                (b'b' | b'c', Some(b'r')) => Some(2),
                _ => None,
            };
            if let Some(prefix) = prefix {
                let mut j = i + prefix;
                let mut hashes = 0;
                while j < n && source[j] == b'#' {
                    hashes += 1;
                    j += 1;
                }
                if source.get(j) == Some(&b'"') {
                    let mut k = j + 1;
                    while k < n {
                        if source[k] == b'"'
                            && source
                                .get(k + 1..k + 1 + hashes)
                                .is_some_and(|h| h.iter().all(|&b| b == b'#'))
                        {
                            k += 1 + hashes;
                            break;
                        }
                        k += 1;
                    }
                    blank(&mut out, i, k.min(n));
                    i = k;
                    continue;
                }
            }
            // Byte and C strings, b".." and c"..", and byte characters, b'x'.
            if matches!(c, b'b' | b'c') && source.get(i + 1) == Some(&b'"') {
                let end = string_end(source, i + 1);
                blank(&mut out, i, end);
                i = end;
                continue;
            }
            if c == b'b'
                && source.get(i + 1) == Some(&b'\'')
                && let Some(length) = character_literal_length(&source[i + 1..])
            {
                blank(&mut out, i, i + 1 + length);
                i += 1 + length;
                continue;
            }
        }
        if c == b'"' {
            let end = string_end(source, i);
            blank(&mut out, i, end);
            i = end;
            continue;
        }
        if c == b'\''
            && let Some(length) = character_literal_length(&source[i..])
        {
            blank(&mut out, i, i + length);
            i += length;
            continue;
        }
        i += 1;
    }
    out
}

/// The end (one past the closing quote) of the string whose opening quote is at `open`.
fn string_end(source: &[u8], open: usize) -> usize {
    let mut j = open + 1;
    while j < source.len() && source[j] != b'"' {
        j += if source[j] == b'\\' { 2 } else { 1 };
    }
    (j + 1).min(source.len())
}

/// The length of the character literal at the start of `s`, which begins with `'`; `None` when the
/// quote starts a lifetime or a label instead.
fn character_literal_length(s: &[u8]) -> Option<usize> {
    match s.get(1)? {
        b'\\' => match s.get(2)? {
            b'x' => Some(6),
            b'u' => Some(find(s, b"}", 0)? + 2),
            _ => Some(4),
        },
        &lead => {
            let width = match lead {
                0x00..=0x7f => 1,
                0xc0..=0xdf => 2,
                0xe0..=0xef => 3,
                _ => 4,
            };
            (s.get(1 + width) == Some(&b'\'')).then_some(2 + width)
        }
    }
}

/// Blanks every item, field or statement marked `#[cfg(test)]` (or `#[cfg(all(test, ..))]`), and
/// the whole file under `#![cfg(test)]`.
fn blank_test_only_items(code: &mut [u8]) {
    if find(code, b"#![cfg(test)]", 0).is_some() {
        let n = code.len();
        blank(code, 0, n);
        return;
    }
    // Found once up front: blanking an item never moves what follows it.
    let mut starts: Vec<usize> = code
        .windows(b"#[cfg(test)]".len())
        .enumerate()
        .filter(|(_, w)| *w == b"#[cfg(test)]")
        .map(|(k, _)| k)
        .chain(
            code.windows(b"#[cfg(all(test".len())
                .enumerate()
                .filter(|(_, w)| *w == b"#[cfg(all(test")
                .map(|(k, _)| k),
        )
        .collect();
    starts.sort_unstable();
    let mut from = 0;
    for start in starts {
        if start < from {
            continue; // inside an item already blanked
        }
        let attribute_end = matching_close(code, start + 1) + 1;
        let end = item_end(code, attribute_end);
        blank(code, start, end);
        from = end.max(start + 1);
    }
}

/// Where the item, field or statement that starts at or after `start` ends.
fn item_end(code: &[u8], start: usize) -> usize {
    let n = code.len();
    let mut i = skip_whitespace(code, start);
    while code[i..].starts_with(b"#[") {
        i = skip_whitespace(code, matching_close(code, i + 1) + 1);
    }
    // The item's keyword, past its visibility and qualifiers.
    let mut j = i;
    let kind = loop {
        j = skip_whitespace(code, j);
        let word_start = j;
        while j < n && is_identifier_byte(code[j]) {
            j += 1;
        }
        let word = &code[word_start..j];
        match word {
            b"pub" => {
                let next = skip_whitespace(code, j);
                if code.get(next) == Some(&b'(') {
                    j = matching_close(code, next) + 1;
                }
            }
            b"unsafe" | b"async" | b"extern" | b"default" => {}
            b"const" => {
                let next = skip_whitespace(code, j);
                if !code[next..].starts_with(b"fn")
                    && !code[next..].starts_with(b"unsafe")
                    && !code[next..].starts_with(b"async")
                {
                    break word.to_vec();
                }
            }
            // `extern "C"` leaves only spaces where its string was.
            b"" => break Vec::new(),
            _ => break word.to_vec(),
        }
    };
    let ends_with_a_block = matches!(
        kind.as_slice(),
        b"fn" | b"mod" | b"impl" | b"trait" | b"struct" | b"enum" | b"union" | b"macro_rules"
    ) || code.get(i) == Some(&b'{');

    let mut depth = 0usize;
    let mut k = i;
    while k < n {
        match code[k] {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                if depth == 0 {
                    return k; // the end of the enclosing item
                }
                depth -= 1;
                if depth == 0 && code[k] == b'}' && ends_with_a_block {
                    return k + 1;
                }
            }
            b';' if depth == 0 => return k + 1,
            b',' if depth == 0 && !ends_with_a_block => return k + 1,
            _ => {}
        }
        k += 1;
    }
    n
}

// ---------------------------------------------------------------------
// Byte-level helpers
// ---------------------------------------------------------------------

fn is_identifier_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_' || b >= 0x80
}

fn blank(code: &mut [u8], start: usize, end: usize) {
    for b in &mut code[start..end] {
        if *b != b'\n' {
            *b = b' ';
        }
    }
}

fn find(haystack: &[u8], needle: &[u8], from: usize) -> Option<usize> {
    haystack
        .get(from..)?
        .windows(needle.len())
        .position(|w| w == needle)
        .map(|p| p + from)
}

fn skip_whitespace(code: &[u8], mut i: usize) -> usize {
    while i < code.len() && code[i].is_ascii_whitespace() {
        i += 1;
    }
    i
}

/// The position of the bracket that closes the one at `open`.
fn matching_close(code: &[u8], open: usize) -> usize {
    let mut depth = 0usize;
    for (k, &b) in code.iter().enumerate().skip(open) {
        match b {
            b'(' | b'[' | b'{' => depth += 1,
            b')' | b']' | b'}' => {
                depth -= 1;
                if depth == 0 {
                    return k;
                }
            }
            _ => {}
        }
    }
    code.len() - 1
}

/// The next `keyword` at or after `from` that stands as a whole word and is not a path segment.
fn find_keyword(code: &[u8], keyword: &[u8], mut from: usize) -> Option<usize> {
    while let Some(p) = find(code, keyword, from) {
        let before_ok = p == 0 || !(is_identifier_byte(code[p - 1]) || code[p - 1] == b':');
        let after_ok = code
            .get(p + keyword.len())
            .is_none_or(|&b| !is_identifier_byte(b));
        if before_ok && after_ok {
            return Some(p);
        }
        from = p + 1;
    }
    None
}

/// Each `keyword name` in `code`: the keyword's position, the name, and where the name ends.
fn keyword_followed_by_ident(code: &[u8], keyword: &[u8]) -> Vec<(usize, String, usize)> {
    let mut found = Vec::new();
    let mut from = 0;
    while let Some(p) = find_keyword(code, keyword, from) {
        from = p + keyword.len();
        let start = skip_whitespace(code, from);
        if start == from {
            continue;
        }
        let mut end = start;
        while end < code.len() && is_identifier_byte(code[end]) {
            end += 1;
        }
        if end > start {
            found.push((
                p,
                String::from_utf8_lossy(&code[start..end]).into_owned(),
                end,
            ));
        }
    }
    found
}

// ---------------------------------------------------------------------
// Graph helpers
// ---------------------------------------------------------------------

fn split_path(path: &str) -> ModulePath {
    path.split("::").map(str::to_string).collect()
}

fn join(names: &BTreeSet<String>) -> String {
    names.iter().cloned().collect::<Vec<_>>().join(", ")
}

/// The groups of two or more modules that each reach every other (Tarjan's algorithm).
fn strongly_connected_groups<V>(
    graph: &BTreeMap<String, BTreeMap<String, V>>,
) -> Vec<BTreeSet<String>> {
    struct State<'g> {
        next_index: usize,
        index: BTreeMap<&'g str, usize>,
        low: BTreeMap<&'g str, usize>,
        stack: Vec<&'g str>,
        on_stack: BTreeSet<&'g str>,
        groups: Vec<BTreeSet<String>>,
    }
    fn visit<'g, V>(
        node: &'g str,
        graph: &'g BTreeMap<String, BTreeMap<String, V>>,
        s: &mut State<'g>,
    ) {
        s.index.insert(node, s.next_index);
        s.low.insert(node, s.next_index);
        s.next_index += 1;
        s.stack.push(node);
        s.on_stack.insert(node);
        for next in graph.get(node).into_iter().flat_map(|t| t.keys()) {
            let next = next.as_str();
            if !s.index.contains_key(next) {
                visit(next, graph, s);
                let low = s.low[node].min(s.low[next]);
                s.low.insert(node, low);
            } else if s.on_stack.contains(next) {
                let low = s.low[node].min(s.index[next]);
                s.low.insert(node, low);
            }
        }
        if s.low[node] == s.index[node] {
            let mut group = BTreeSet::new();
            loop {
                let member = s.stack.pop().expect("the node is on the stack");
                s.on_stack.remove(member);
                group.insert(member.to_string());
                if member == node {
                    break;
                }
            }
            if group.len() > 1 {
                s.groups.push(group);
            }
        }
    }
    let mut state = State {
        next_index: 0,
        index: BTreeMap::new(),
        low: BTreeMap::new(),
        stack: Vec::new(),
        on_stack: BTreeSet::new(),
        groups: Vec::new(),
    };
    for node in graph.keys() {
        if !state.index.contains_key(node.as_str()) {
            visit(node, graph, &mut state);
        }
    }
    state.groups
}

/// Every edge between members of `group`, fewest references first — a new import that closes a
/// cycle is usually the lone one — each with up to five of its references.
fn describe_edges_within(
    graph: &BTreeMap<String, BTreeMap<String, Vec<&Reference>>>,
    group: &BTreeSet<String>,
) -> String {
    let mut edges: Vec<(&String, &String, &Vec<&Reference>)> = Vec::new();
    for from in group {
        for (to, references) in graph.get(from).into_iter().flatten() {
            if group.contains(to) {
                edges.push((from, to, references));
            }
        }
    }
    edges.sort_by_key(|(from, to, references)| (references.len(), *from, *to));
    let mut text = String::new();
    for (from, to, references) in edges {
        let count = references.len();
        let noun = if count == 1 {
            "reference"
        } else {
            "references"
        };
        let _ = writeln!(text, "  {from} -> {to}, {count} {noun}:");
        for reference in references.iter().take(5) {
            let _ = writeln!(text, "    {}", reference.located());
        }
        if references.len() > 5 {
            let _ = writeln!(text, "    ... and {} more", references.len() - 5);
        }
    }
    text
}
