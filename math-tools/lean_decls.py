"""Approximate declaration and dependency parser for (obfuscated) Lean 4 projects.

Written for the study of the Alpöge–Anonymous–Claude Lean release under
``math/alpoge-arithmetic`` (see ``notes/math/absolute-shtuka.md``).  It does **not**
elaborate Lean: it reads the source text, tracks ``namespace``/``section``/``open``
scopes, collects every top-level declaration (``def``, ``theorem``, ``structure`` with its
fields, ``class``, ``inductive`` with its constructors, ``instance`` ...) and resolves the
identifiers in each declaration against the project's own declarations with Lean's
name-resolution order (current namespaces innermost first, then ``open`` namespaces,
then the root).  Identifiers that resolve to nothing in the project (Mathlib, local
variables) are dropped.

The result is an **over-approximation** of the true dependency graph in three known ways
(documented so that cones computed from it are read correctly):

* local binders that shadow a global name count as a reference to the global name;
* generalized field notation ``x.f`` is resolved by suffix when the suffix is rare;
* ``variable`` binders are attached to every later declaration of the scope that
  mentions the bound name (instance binders ``[...]`` whenever their variables are used).

References that Lean could not make are removed after resolution: a declaration can only
be named from a module whose transitive imports contain its module, so every reference that
fails this test (``filter_by_imports``, parser v6+) is dropped.  This removes most suffix
artefacts of field notation (``h.injective`` → an unrelated ``Foo.injective``).  Homonyms
(the same full name declared in two files; the first one wins) can make the filter drop a
real reference: a small under-approximation.

There is also an **under-approximation**: anonymous instances are found by type-class
resolution, which the parser cannot see; with ``with_instances=True`` every instance of a
class in the cone is added (an over-approximation again).

Usage (CLI)::

    python math-tools/lean_decls.py cone  <project_src> <decl> [--show 40]
    python math-tools/lean_decls.py roots <project_src>
    python math-tools/lean_decls.py common <project_src> [--top 60]
    python math-tools/lean_decls.py show <project_src> <decl>
    python math-tools/lean_decls.py path <project_src> <decl> <target> [--strict]

``<project_src>`` is the ``src`` folder of one project.  Parsed projects are cached in
``local/math-tools-cache`` (git-ignored).
"""

from __future__ import annotations

import argparse
import hashlib
import os
import pickle
import re
import sys
from collections import defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path

DECL_KEYWORDS = (
    "theorem",
    "lemma",
    "def",
    "abbrev",
    "structure",
    "class",
    "inductive",
    "instance",
    "opaque",
    "axiom",
)
MODIFIERS = (
    "noncomputable",
    "private",
    "protected",
    "public",
    "partial",
    "unsafe",
    "scoped",
    "local",
    "nonrec",
)
# An identifier: unicode letters, digits, subscripts, ', !, ? ; dotted components.
_ID_ATOM = r"(?:«[^»]*»|[^\W\d][\w'!?₀-₉ₐ-ₜ]*)"
ID_RE = re.compile(r"(?<![\w'.])@?\.?(?:_root_\.)?" + _ID_ATOM + r"(?:\." + _ID_ATOM + r")*")
NAME_RE = r"(?:_root_\.)?" + _ID_ATOM + r"(?:\." + _ID_ATOM + r")*"
ATTR_RE = re.compile(r"^@\[[^\]]*\]\s*")
COMMENT_LINE_RE = re.compile(r"--.*$")
BLOCK_COMMENT_RE = re.compile(r"/-.*?-/", re.S)
STRING_RE = re.compile(r'"(?:[^"\\]|\\.)*"')

LEAN_KEYWORDS = frozenset(
    """fun λ let have show from by at with match if then else do return for in
    Type Sort Prop where extends deriving calc suffices obtain rcases intro exact
    simp rw refine apply this true false and or not""".split()
)


@dataclass
class Decl:
    """One declaration found in the source."""

    name: str  # full name, e.g. ``w439130.w873140.w053171``
    kind: str  # theorem, def, structure, field, ctor, instance, export ...
    file: str  # module name, e.g. ``P.M95433``
    line: int  # 1-based line of the declaration keyword
    header: str  # text up to ``:=`` / ``where`` (the signature)
    refs: set[str] = field(default_factory=set)  # resolved full names
    parent: str | None = None  # for fields / constructors: the structure
    weak: set[str] = field(default_factory=set)  # refs found only by a suffix guess


@dataclass
class Project:
    """All declarations of one Lean project plus its import graph."""

    root: str
    decls: dict[str, Decl] = field(default_factory=dict)
    imports: dict[str, list[str]] = field(default_factory=dict)
    instances_of: dict[str, set[str]] = field(default_factory=dict)
    dropped: int = 0  # references removed by the import filter (see ``filter_by_imports``)

    # ------------------------------------------------------------------ queries
    def cone(self, roots, with_instances: bool = False, strict: bool = False) -> set[str]:
        """Transitive dependency cone (declarations) of ``roots``.

        ``strict=True`` ignores the references found only by a suffix guess (``Decl.weak``,
        mostly generalized field notation ``x.f`` on a local ``x``): a tighter estimate
        that may miss genuine field projections.
        """
        seen: set[str] = set()
        todo = deque(r for r in roots if r in self.decls)
        while todo:
            n = todo.popleft()
            if n in seen:
                continue
            seen.add(n)
            d = self.decls[n]
            nxt = set(d.refs) - d.weak if strict else set(d.refs)
            if d.parent:
                nxt.add(d.parent)
            if with_instances:
                nxt |= self.instances_of.get(n, set())
            todo.extend(x for x in nxt if x not in seen and x in self.decls)
        return seen

    def path(self, src: str, dst: str, strict: bool = False) -> list[str] | None:
        """A shortest dependency path ``src → … → dst`` (breadth first), or ``None``."""
        prev: dict[str, str | None] = {src: None}
        todo = deque([src])
        while todo:
            n = todo.popleft()
            if n == dst:
                out = [n]
                while prev[out[-1]] is not None:
                    out.append(prev[out[-1]])  # type: ignore[arg-type]
                return out[::-1]
            d = self.decls.get(n)
            if d is None:
                continue
            refs = set(d.refs) - d.weak if strict else set(d.refs)
            nxt = refs | ({d.parent} if d.parent else set())
            for r in sorted(nxt):
                if r not in prev and r in self.decls:
                    prev[r] = n
                    todo.append(r)
        return None

    def import_closure(self, modules) -> set[str]:
        seen: set[str] = set()
        todo = deque(modules)
        while todo:
            m = todo.popleft()
            if m in seen:
                continue
            seen.add(m)
            todo.extend(i for i in self.imports.get(m, []) if i not in seen)
        return seen

    def statement_roots(self) -> dict[str, list[str]]:
        """Declarations of every ``Statements/*Proved*.lean`` file, by file."""
        out: dict[str, list[str]] = defaultdict(list)
        for d in self.decls.values():
            if d.file.startswith("Statements.") and "Proved" in d.file:
                out[d.file].append(d.name)
        return dict(out)


# ---------------------------------------------------------------------- parsing
def _strip_comments(text: str) -> str:
    def blank(m: re.Match) -> str:  # keep line numbers
        return "\n" * m.group(0).count("\n")

    text = BLOCK_COMMENT_RE.sub(blank, text)
    text = STRING_RE.sub('""', text)
    return "\n".join(COMMENT_LINE_RE.sub("", ln) for ln in text.split("\n"))


def identifiers(text: str) -> list[str]:
    """Identifier tokens of a piece of Lean text (``@``, leading ``.``, ``_root_.`` kept)."""
    return [t for t in ID_RE.findall(text) if t.lstrip("@.") not in LEAN_KEYWORDS]


def _split_command(line: str):
    """Return (modifiers_stripped_line, is_command) for a column-0 line."""
    s = line
    while True:
        m = ATTR_RE.match(s)
        if m:
            s = s[m.end() :]
            continue
        w = s.split(" ", 1)
        if w[0] in MODIFIERS and len(w) > 1:
            s = w[1].lstrip()
            continue
        break
    return s


_HEADER_END = re.compile(r":=|\bwhere\b|\|")


@dataclass
class _Scope:
    kind: str  # namespace / section
    ns: list[str]
    n_opens: int
    n_vars: int


def parse_file(text: str, module: str):
    """Parse one file. Returns (imports, raw_decls).

    ``raw_decls`` entries are tuples ``(kind, fullname, line, header, body_tokens,
    resolution_namespaces, opens, parent)`` whose tokens are not yet resolved.
    """
    text = _strip_comments(text)
    lines = text.split("\n")
    imports: list[str] = []
    raw: list[tuple] = []
    ns: list[str] = []
    opens: list[str] = []
    variables: list[tuple[set[str], list[str], bool]] = []  # (names, tokens, is_inst)
    scopes: list[_Scope] = []

    # group lines into commands: a command starts at a non-indented, non-empty line
    commands: list[tuple[int, list[str]]] = []
    for i, ln in enumerate(lines):
        if ln and not ln[0].isspace() and not ln.startswith(("|", ")", "]", "}", "⟩", "·")):
            commands.append((i + 1, [ln]))
        elif commands:
            commands[-1][1].append(ln)

    for lineno, cmd_lines in commands:
        first = cmd_lines[0]
        body = "\n".join(cmd_lines)
        once_opens: list[str] = []
        s = _split_command(first)
        # ``open A B in <decl>`` on one line
        while s.startswith("open ") and " in " in s:
            head, _, rest = s.partition(" in ")
            once_opens += [w for w in head.split()[1:] if not w.startswith("(")]
            s = _split_command(rest.lstrip())
            if not s:
                break
        if s.startswith("open ") and s.rstrip().endswith(" in") and len(cmd_lines) > 1:
            once_opens += [w for w in s.split()[1:-1] if not w.startswith("(")]
            s = _split_command(cmd_lines[1].strip())
        word = s.split(" ", 1)[0].split("\n")[0] if s else ""

        if word in ("import",) or (first.startswith("public import")):
            imports.append(s.split()[-1] if word == "import" else first.split()[-1])
            continue
        if word == "namespace":
            comps = s.split()[1].split(".")
            scopes.append(_Scope("namespace", comps, len(opens), len(variables)))
            ns = ns + comps
            continue
        if word == "section" or s.startswith("section") or first.endswith(" section"):
            scopes.append(_Scope("section", [], len(opens), len(variables)))
            continue
        if word == "end":
            if scopes:
                sc = scopes.pop()
                if sc.kind == "namespace":
                    ns = ns[: len(ns) - len(sc.ns)]
                del opens[sc.n_opens :]
                del variables[sc.n_vars :]
            continue
        if word == "open":
            toks = re.sub(r"\([^)]*\)", " ", s).split()[1:]
            opens += [t for t in toks if t not in ("in", "scoped", "hiding", "renaming")]
            continue
        if word == "export":
            target = s.split()[1]
            names = re.findall(r"\(([^)]*)\)", s)
            for grp in names:
                for nm in grp.split():
                    full = ".".join(ns + [nm])
                    raw.append(("export", full, lineno, s, [target + "." + nm], ns, opens[:], None))
            continue
        if word in ("variable", "include", "omit"):
            if word == "variable":
                for grp in re.findall(r"[\[({⦃]([^\[\](){}⦃⦄]*)[\])}⦄]", body):
                    if ":" in grp:
                        names_part, _, typ = grp.partition(":")
                        names = set(names_part.split())
                    else:
                        names, typ = set(), grp
                    toks = identifiers(typ)
                    inst = not names or body[body.find(grp) - 1] == "["
                    if inst and not names:
                        names = {t for t in toks if len(t) == 1 or not t[0].isalpha()} or set()
                    variables.append((names, toks, inst))
            continue
        if word not in DECL_KEYWORDS:
            continue

        kind = "theorem" if word == "lemma" else word
        rest = s[len(word) :].strip()
        m = re.match(r"(?:\(priority\s*:=\s*\w+\)\s*)?(" + NAME_RE + ")", rest)
        anon = kind == "instance" and (not m or rest.startswith(("(", "{", "[", ":")))
        if anon or not m:
            if kind != "instance":
                continue
            short = f"_inst@{module}:{lineno}"
        else:
            short = m.group(1)
        if short.startswith("_inst@"):
            full = short
        elif short.startswith("_root_."):  # ``theorem _root_.a.b`` ignores the namespace
            full = short[len("_root_.") :]
        else:
            full = ".".join(ns + [short]).replace("_root_.", "")
        hm = _HEADER_END.search(body)
        header = body[: hm.start()] if hm else body
        toks = identifiers(body)
        tokset = {t.lstrip("@.") for t in toks}
        for names, vtoks, inst in variables:
            if names & tokset or (inst and not names):
                toks += vtoks
        decl_ns = (ns + short.split(".")[:-1]) if not short.startswith("_inst@") else ns
        raw.append((kind, full, lineno, header.strip(), toks, decl_ns, opens + once_opens, None))

        if kind in ("structure", "class", "inductive"):
            # fields: indented ``name ... : type`` lines after ``where``; ctors: ``| name``
            after = body[hm.end() :] if hm else ""
            if kind == "inductive":
                for c in re.findall(r"\|\s*(" + _ID_ATOM + ")", body):
                    raw.append(("ctor", f"{full}.{c}", lineno, "", [], decl_ns, opens[:], full))
            else:
                raw.append(("ctor", f"{full}.mk", lineno, "", [], decl_ns, opens[:], full))
                for fl in after.split("\n"):
                    fm = re.match(r"^\s{2,4}(" + _ID_ATOM + r")\s*(?:[({\[][^:]*)?:\s*(.*)", fl)
                    if fm and fm.group(1) not in LEAN_KEYWORDS:
                        raw.append(
                            (
                                "field",
                                f"{full}.{fm.group(1)}",
                                lineno,
                                fl.strip(),
                                identifiers(fm.group(2)),
                                decl_ns + [short.split(".")[-1]],
                                opens[:],
                                full,
                            )
                        )
    return imports, raw


def _module_name(src: Path, path: Path) -> str:
    return ".".join(path.relative_to(src).with_suffix("").parts)


def build_project(src: str | Path, files: dict[str, str] | None = None) -> Project:
    """Parse a project. ``files`` maps module name → text (for tests); else read ``src``."""
    proj = Project(root=str(src))
    raws: list[tuple] = []
    if files is None:
        files = {}
        srcp = Path(src)
        for p in sorted(srcp.rglob("*.lean")):
            if ".lake" in p.parts:
                continue
            files[_module_name(srcp, p)] = p.read_text(encoding="utf-8", errors="replace")
    for mod, text in files.items():
        imps, raw = parse_file(text, mod)
        proj.imports[mod] = imps
        raws += [(mod, r) for r in raw]

    for mod, (kind, full, line, header, _t, _n, _o, parent) in raws:
        if full not in proj.decls:  # first definition wins (homonyms are rare)
            proj.decls[full] = Decl(full, kind, mod, line, header, parent=parent)

    names = set(proj.decls)
    by_last: dict[str, list[str]] = defaultdict(list)
    for n in names:
        by_last[n.rsplit(".", 1)[-1]].append(n)

    def resolve(tok: str, nsl: list[str], opens: list[str], suffix: bool = True) -> str | None:
        """Lean's lookup order; ``suffix=False`` disables the guesses by last component."""
        t = tok.lstrip("@")
        if t.startswith("."):
            if not suffix:
                return None
            cands = by_last.get(t[1:].split(".")[0], [])
            return cands[0] if len(cands) == 1 else None
        if t.startswith("_root_."):
            t = t[7:]
            return t if t in names else None
        for k in range(len(nsl), -1, -1):
            c = ".".join(nsl[:k] + [t])
            if c in names:
                return c
        for o in opens:
            c = f"{o}.{t}"
            if c in names:
                return c
            for k in range(len(nsl), 0, -1):  # opens are resolved relative to namespaces
                c = ".".join(nsl[:k] + [o, t])
                if c in names:
                    return c
        parts = t.split(".")
        if len(parts) > 1:  # x.f field notation, or A.b with A opened: try the tail
            r = resolve(".".join(parts[1:]), nsl, opens, suffix)
            if r:
                return r
            if not suffix:
                return None
            cands = by_last.get(parts[-1], [])
            if 0 < len(cands) <= 2:
                return cands[0]
        return None

    for mod, (kind, full, _line, _h, toks, nsl, opens, _parent) in raws:
        d = proj.decls.get(full)
        if d is None or d.file != mod:
            continue
        for tok in set(toks):
            r = resolve(tok, nsl, opens)
            if r and r != full:
                d.refs.add(r)
                if resolve(tok, nsl, opens, suffix=False) != r:
                    d.weak.add(r)
            parts = tok.lstrip("@.").split(".")
            for k in range(len(parts) - 1, 0, -1):
                # ``h.f`` where ``h`` is a declaration and ``f`` a field of its type
                head = ".".join(parts[:k])
                if head in LEAN_KEYWORDS or head == "_root_":
                    break
                rh = resolve(head, nsl, opens) if k > 1 or head[0].isalpha() else None
                if rh and rh != full and rh != r:
                    d.refs.add(rh)
                    break
        if kind == "instance":
            heads = [r for r in d.refs if proj.decls[r].kind == "class"]
            for h in heads:
                proj.instances_of.setdefault(h, set()).add(full)
        if kind == "export":
            d.refs |= {r for t in toks if (r := resolve(t, [], []))}
    filter_by_imports(proj)
    return proj


def import_masks(proj: Project) -> dict[str, int]:
    """Transitive import closure of every module, as a bit mask over the modules.

    Modules not in the project (``Mathlib``) are ignored.  Iterative depth-first
    post-order, so deep import chains do not hit the recursion limit.
    """
    mods = sorted(proj.imports)
    idx = {m: i for i, m in enumerate(mods)}
    mask: dict[str, int] = {}
    for start in mods:
        if start in mask:
            continue
        stack = [(start, False)]
        while stack:
            m, done = stack.pop()
            if m in mask:
                continue
            deps = [i for i in proj.imports.get(m, []) if i in idx]
            if done:
                acc = 1 << idx[m]
                for i in deps:
                    acc |= mask.get(i, 0)
                mask[m] = acc
                continue
            stack.append((m, True))
            stack.extend((i, False) for i in deps if i not in mask)
    return mask


def filter_by_imports(proj: Project) -> int:
    """Drop every reference to a declaration whose module the referring module cannot see.

    Lean can only name a declaration of a module in the import closure of the current
    file, so such a reference is certainly a parser artefact (typically generalized field
    notation ``h.injective`` resolved by suffix to an unrelated ``Foo.injective``).  This
    removes the main source of over-approximation without elaborating anything.  Returns
    the number of references dropped (also stored in ``proj.dropped``).
    """
    if not proj.imports:
        return 0
    mods = sorted(proj.imports)
    bit = {m: 1 << i for i, m in enumerate(mods)}
    mask = import_masks(proj)
    dropped = 0
    for d in proj.decls.values():
        mk = mask.get(d.file)
        if mk is None:
            continue
        bad = {r for r in d.refs if (b := bit.get(proj.decls[r].file)) is not None and not mk & b}
        if bad:
            d.refs -= bad
            d.weak -= bad
            dropped += len(bad)
    proj.dropped = dropped
    return dropped


def load_project(src: str | Path, cache_dir: str | Path | None = None) -> Project:
    """Parse ``src`` with an on-disk pickle cache keyed by path and file count."""
    src = Path(src).resolve()
    if cache_dir is None:
        here = Path(__file__).resolve().parent.parent
        cache_dir = here / "local" / "math-tools-cache"
    cache_dir = Path(cache_dir)
    nfiles = sum(1 for _ in src.rglob("*.lean"))
    key = hashlib.sha1(f"{src}:{nfiles}:v7".encode()).hexdigest()[:16]
    cp = cache_dir / f"{src.parent.name}-{key}.pkl"
    if cp.exists():
        try:
            with cp.open("rb") as fh:
                return pickle.load(fh)
        except (AttributeError, EOFError, pickle.UnpicklingError):
            cp.unlink()
    proj = build_project(src)
    cache_dir.mkdir(parents=True, exist_ok=True)
    with cp.open("wb") as fh:
        pickle.dump(proj, fh)
    return proj


# -------------------------------------------------------------------- analyses
def common_cone(
    proj: Project, with_instances: bool = False, strict: bool = False
) -> tuple[set[str], dict[str, set]]:
    """Intersection of the dependency cones of every ``Proved`` statement file."""
    cones = {
        f: proj.cone(rs, with_instances=with_instances, strict=strict)
        for f, rs in proj.statement_roots().items()
    }
    common = set.intersection(*cones.values()) if cones else set()
    return common, cones


def cone_heights(proj: Project, subset: set[str]) -> dict[str, int]:
    """Size of each declaration's own cone inside ``subset`` (how much it builds on)."""
    return {n: len(proj.cone([n]) & subset) for n in subset}


def top_structures(proj: Project, subset: set[str], k: int = 40):
    """Structures/classes of ``subset`` ranked by in-subset fan-in (how many use them)."""
    fan_in: dict[str, int] = defaultdict(int)
    for n in subset:
        for r in proj.decls[n].refs:
            if r in subset:
                fan_in[r] += 1
    ranked = sorted(
        (n for n in subset if proj.decls[n].kind in ("structure", "class", "def", "abbrev")),
        key=lambda n: -fan_in[n],
    )
    return [(n, proj.decls[n].kind, fan_in[n]) for n in ranked[:k]]


def _main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("cmd", choices=["cone", "roots", "common", "show", "path"])
    ap.add_argument("src")
    ap.add_argument("decl", nargs="?")
    ap.add_argument("target", nargs="?")
    ap.add_argument("--show", type=int, default=40)
    ap.add_argument("--top", type=int, default=60)
    ap.add_argument("--instances", action="store_true")
    ap.add_argument("--strict", action="store_true", help="ignore suffix-guessed references")
    a = ap.parse_args(argv)
    os.nice(10) if hasattr(os, "nice") else None
    proj = load_project(a.src)
    if a.cmd == "roots":
        for f, rs in sorted(proj.statement_roots().items()):
            print(f, len(proj.cone(rs, a.instances, a.strict)), " ".join(rs))
    elif a.cmd == "show":
        d = proj.decls[a.decl]
        print(d.kind, d.name, d.file, d.line)
        print(d.header)
        print("refs:", " ".join(sorted(d.refs)))
        print("weak:", " ".join(sorted(d.weak)))
    elif a.cmd == "path":
        for n in proj.path(a.decl, a.target, a.strict) or ["(no path)"]:
            d = proj.decls.get(n)
            print(f"{n}  [{d.file}:{d.line}]" if d else n)
    elif a.cmd == "cone":
        c = proj.cone([a.decl], a.instances, a.strict)
        print(len(c), "declarations;", len({proj.decls[n].file for n in c}), "files")
        for n, kind, fi in top_structures(proj, c, a.show):
            print(f"{fi:6d} {kind:10s} {n}")
    elif a.cmd == "common":
        common, cones = common_cone(proj, a.instances, a.strict)
        for f, c in sorted(cones.items()):
            print(f"{len(c):7d}  {f}")
        print(len(common), "declarations in the common cone")
        for n, kind, fi in top_structures(proj, common, a.top):
            print(f"{fi:6d} {kind:10s} {n}  [{proj.decls[n].file}]")
    return 0


if __name__ == "__main__":
    # re-import as a module so that cached pickles name ``lean_decls.Project``
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import lean_decls

    sys.exit(lean_decls._main())
