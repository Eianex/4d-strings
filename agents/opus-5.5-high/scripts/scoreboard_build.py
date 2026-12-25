# ruff: noqa: E501, E731
"""Common table of the leading contents (task scoreboard): cells read by hand from the pushed reports, order of the rows computed here.

A cell is [level, evidence, reference, note]. Levels and tests: reports/local-scoreboard.md. Nothing is recomputed.
Run: python scoreboard_build.py   writes data/scoreboard.json and prints the ranking and the Markdown table.
"""

import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
R = "reports/"
REF = {  # name: (branch without the prefix opus-5.5-high/, SHA, file)
    "check": ("local-a2cubed-check", "7ac47218", R + "local-a2cubed-check.md"),
    "wcheck": ("local-wide-check", "b8e38125", R + "local-wide-check.md"),
    "wall": ("local-wide-check-all", "c2567065", R + "local-wide-check-all.md"),
    "f78": ("a2cubed-filters", "e195485e", R + "a2cubed-filters.md"),
    "f91": ("a2cubed-filters-91", "ee601730", R + "a2cubed-filters-91.md"),
    "w2f": ("local-wide2-filters", "a0490204", "data/wide2_filters_table.md"),
    "w2j": ("local-wide2-filters", "a0490204", "data/wide2_filters_joint.jsonl"),
    "w2s": ("local-wide2-filters", "a0490204", "data/wide2_filters_sweep.txt"),
    "w2c": ("local-wide2-filters", "a0490204", "data/wide2_filters_ceiling.jsonl"),
    "wide2": ("local-wide-2", "a37630a9", R + "local-wide-2.md"),
    "lean": ("local-lean-fine", "ceeabef9", R + "local-lean-fine.md"),
    "chal": ("a2cubed-28-challenge", "a5ea5d0a", R + "a2cubed-28-challenge.md"),
    "a28": ("a2cubed-28", "21927a2b", R + "a2cubed-28.md"),
    "joint": ("a2cubed-28-joint", "fabeb502", R + "a2cubed-28-joint.md"),
    "cone": ("a2cubed-28-cone", "542479c0", R + "a2cubed-28-cone.md"),
    "units": ("local-units-rerun", "89faf624", R + "local-units-rerun.md"),
    "dil": ("local-a2cubed-dilaton", "5e7f3c94", R + "local-a2cubed-dilaton.md"),
    "c5": ("local-a2cubed-5", "ea62fd7a", R + "local-a2cubed-5.md"),
    "c51": ("local-a2cubed-51", "aea2cead", R + "local-a2cubed-51.md"),
    "nu": ("a2cubed-51-neutrinos", "b4505444", R + "a2cubed-51-neutrinos.md"),
    "told": ("local-triality-old", "90aef9d3", R + "local-triality-old.md"),
    "c37": ("local-a2cubed-37", "8aa09910", R + "local-a2cubed-37.md"),
    "wp": ("local-wide-proton", "c8b07746", R + "local-wide-proton.md"),
    "pt": ("local-protected-two", "f50c1ed9", R + "local-protected-two.md"),
    "b8h": ("local-b8-hidden", "e6925535", R + "local-b8-hidden.md"),
    "b8w": ("a2cubed-b8-walk", "a21b0c50", R + "a2cubed-b8-walk.md"),
    "zero": ("local-zero-scan", "6f20c92c", R + "local-zero-scan.md"),
    "tb": ("local-triality-bounds", "3d4218c6", R + "local-triality-bounds.md"),
    "ah": ("local-alist-hidden", "c27e1a94", R + "local-alist-hidden.md"),
    "aw": ("a2cubed-alist-walk", "abf3daaa", R + "a2cubed-alist-walk.md"),
    "wt": ("local-wide-tests", "c47517cf", R + "local-wide-tests.md"),
    "mu": ("local-mu-nogo", "5aec7aec", R + "local-mu-nogo.md"),
    "lv": ("local-light-vector", "c1a7bbf7", R + "local-light-vector.md"),
    "lr": ("local-lr-check", "546701dc", R + "local-lr-check.md"),
    "pc": ("local-parity-ceiling", "74b9ba56", R + "local-parity-ceiling.md"),
    "z6f": ("local-z6ii-forces", "8268b66b", R + "local-z6ii-forces.md"),
    "z6c": ("local-z6ii-check", "0adcd77f", R + "local-z6ii-check.md"),
    "zy": ("z3xz6-yukawas", "f427b939", R + "z3xz6-yukawas.md"),
    "zt": ("local-z3xz6-thresholds", "d96c6145", R + "local-z3xz6-thresholds.md"),
    "zd": ("local-z3xz6-dilaton", "579e4c3d", R + "local-z3xz6-dilaton.md"),
    "zs": ("local-z3xz6-siblings", "148ae138", R + "local-z3xz6-siblings.md"),
    "d28": ("local-det192-28-684", "6dbd7fa4", R + "local-det192-28-684.md"),
}
P, B, N, IN, X, T = "pass", "bounds", "not_found", "impossible_to_n", "impossible", "not_tested"
EX, TWO, ONE, HEU = "exact", "two_codes", "one_code", "heuristic"
CORE = ["top", "proton", "D_flat", "masses", "yukawa", "higgs", "joint", "F_zero", "forces"]
TESTS = ["spectrum", "sm_factor", "pairs", "top", "proton", "net_N", "D_flat", "masses", "yukawa", "higgs", "joint", "F_zero", "forces", "forces_free", "neutrinos", "triplet_exchange", "condensate"]
NT = [T, None, None, ""]
PARITY = "only matter parity: QQQL and uude stay allowed (family-independent W-neutral symmetries of order 2 and 3 scanned)"


def par(ref="f91"):
    return [X, ONE, ref, PARITY]


def z3(n="", ref="f91"):
    return [P, ONE, ref, ("exact Z3, D = 0 with hidden generators " + n).strip()]


def row(content, scenario, pairs, factor, src, cells, table="f91"):
    free = cells.pop("floor", None)
    d = {"spectrum": [P, TWO, src, ""], "sm_factor": [factor, ONE, table, ""], "pairs": [pairs, ONE, table, ""], "top": [P, ONE, table, "cubic, rank 1"]}
    if free:
        d["forces_free"] = [P, ONE, table, free]
    d |= cells
    return {"content": content, "scenario": scenario, "cells": {t: list(d.get(t, NT)) for t in TESTS}}


LOW, DU = "colour floor 2.5 TeV, one loop", "d, u >= 1e16 GeV, one loop"
DIL = [X, ONE, "dil", "nothing in the 78 fixes the coupling"]
ROWS = [
    row("28", "matter parity", 26, True, "check", {
        "floor": DU, "proton": par(), "net_N": [P, ONE, "nu", "0"], "D_flat": [P, TWO, "a28", ""], "masses": [P, ONE, "a28", "all pairs by 7 vevs, set vacuum_degree6_24of25"],
        "yukawa": [P, TWO, "cone", "rank 3 with 6, 7, 6 vevs; bottom as heavy as the top"], "higgs": [P, TWO, "cone", "delayed: mu at 7 vevs; at every order impossible with rank 3 and the d pairs"],
        "joint": [P, ONE, "a28", "same set"], "F_zero": [P, ONE, "joint", "solved, V = 9e-33 to degree 8; not stable at degree 9"],
        "forces": [N, ONE, "units", "four chosen (eps, m_S, sextet, weak triplet); walked vacua miss by 4.9 or more"],
        "triplet_exchange": [N, ONE, "joint", "dimension 6 passes in 33 % of draws, 0 % at degree 9"], "condensate": [X, TWO, "dil", "the hidden SU(2) must break"]}),
    row("5", "no symmetry against QQQL", 18, False, "check", {
        "floor": DU, "proton": [X, ONE, "c5", "no order-2 or order-3 symmetry against QQQL and uude"], "D_flat": [P, ONE, "c5", ""], "masses": [P, ONE, "c5", "set e4"],
        "yukawa": [N, ONE, "c5", "up rank 3 impossible with three of the four H_u (floating point); 59.1 open"], "higgs": [P, EX, "c5", "protected at every order"], "joint": [N, ONE, "c5", "H_u 59.1 undecided"],
        "F_zero": [N, ONE, "c5", "single-term F equations to degree 6 in every set found"], "forces": [P, ONE, "c5", "miss 0.48 with eps and m_S only; 1.8 or more at the m_S the proton wants"],
        "triplet_exchange": [N, ONE, "c5", "asks m_S about 3e11 GeV"], "condensate": DIL}),
    row("27", "triality, published 26-vev set (net 9)", 26, True, "check", {
        "floor": LOW, "proton": z3(), "net_N": [X, EX, "told", "9: nine neutral fermions stay massless"], "D_flat": [P, EX, "c51", ""], "masses": [P, ONE, "c51", ""], "yukawa": [P, ONE, "c51", ""],
        "higgs": [P, ONE, "c51", "delayed: mu at order 11"], "joint": [P, ONE, "c51", "26 vevs"], "F_zero": [N, ONE, "told", "this set breaks the necessary condition at degrees 3 to 8"],
        "forces": [N, ONE, "c51", "five or more chosen masses when mu is small"], "neutrinos": [N, HEU, "c51", ""], "triplet_exchange": [P, ONE, "nu", "forbidden by the Z3"], "condensate": DIL}),
    row("27", "triality, net 0", 26, True, "check", {
        "floor": LOW, "proton": z3(), "net_N": [P, ONE, "told", "0"], "D_flat": [P, ONE, "f91", ""], "masses": [P, ONE, "told", "33 vevs, all pairs by order 8"], "yukawa": [P, ONE, "told", "rank 3 at orders 5, 5, 7"], "higgs": [P, ONE, "told", "delayed: mu absent to 8 vevs; H_d mixes with L"],
        "joint": [P, ONE, "told", "33 vevs"], "F_zero": [N, ONE, "told", "that set cannot give F = 0 with W to degree 8 and generic coefficients; other sets of the class open"],
        "forces": [N, ONE, "told", "eps, m_S, d and Q chosen; misses by 2.2 with one mass"], "neutrinos": [N, ONE, "told", "L H_u N at order 2 with no mass for that N to 6 vevs"], "triplet_exchange": [P, ONE, "nu", "forbidden by the Z3"], "condensate": DIL}),
    row("37", "B + L - 2Y, 39 vevs (net -6)", 26, False, "check", {
        "floor": LOW, "proton": [P, TWO, "c37", ""], "net_N": [X, EX, "c37", "-6"], "D_flat": [P, TWO, "c37", ""], "masses": [P, TWO, "c37", "six vevs"], "yukawa": [P, TWO, "c37", "(3, 3, 3)"],
        "higgs": [P, TWO, "c37", "delayed: mu at 7 vevs"], "joint": [P, TWO, "c37", "39 vevs"], "F_zero": [IN, ONE, "c37", "n = 6: no set has F = 0 and all masses within 6 vevs"], "forces": [N, ONE, "c37", "more than four chosen masses"],
        "neutrinos": [X, EX, "c37", "massless at every order"], "triplet_exchange": [P, TWO, "c37", ""], "condensate": DIL}),
    row("37", "B + L - 2Y, net +3", 26, False, "check", {
        "floor": LOW, "proton": z3(), "net_N": [P, ONE, "c37", "+3"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, ONE, "c37", "n = 8: a u, a d and a doublet pair"], "joint": [IN, ONE, "c37", "n = 8"],
        "triplet_exchange": [P, ONE, "nu", ""], "condensate": DIL}),
    row("47", "triality, net 0", 29, True, "check", {
        "floor": LOW, "proton": z3("(24 characters)"), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, EX, "f78", ""], "masses": [IN, EX, "told", "n = 8: one Q pair"], "yukawa": [P, ONE, "f78", ""],
        "higgs": [N, ONE, "f78", "mu at 4 vevs: 1e16 GeV"], "joint": [IN, EX, "told", "n = 8, both classes"], "F_zero": [N, ONE, "f78", "V = 0 leaves 15 to 22 pairs massless (10 draws)"], "forces": [N, ONE, "f78", "four chosen copies plus eps"],
        "triplet_exchange": [P, ONE, "nu", ""], "condensate": DIL}),
    row("51", "B + L - 2Y", 29, True, "check", {
        "floor": LOW, "proton": [P, TWO, "c51", ""], "net_N": [P, TWO, "c51", "+3"], "D_flat": [P, TWO, "c51", ""], "masses": [P, TWO, "c51", ""], "yukawa": [N, TWO, "c51", "(2, 0, 2) to 6 vevs; the 36-vev set lacks one up quark"],
        "higgs": [P, EX, "c51", "protected at every order (36 vevs)"], "joint": [N, ONE, "c51", "one up quark or one e pair missing"], "forces": [N, ONE, "c51", "five or six chosen masses"], "neutrinos": [N, ONE, "nu", "too heavy"],
        "triplet_exchange": [P, TWO, "c51", ""], "condensate": DIL}),
    row("55", "triality, net -9", 30, True, "check", {
        "floor": LOW, "proton": z3("(one character)"), "net_N": [X, ONE, "f91", "-9"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, ONE, "f91", "n = 6: Q, two e, W"], "yukawa": [B, ONE, "f91", ""], "joint": [IN, ONE, "f91", "n = 6"],
        "F_zero": [N, ONE, "f91", "9 to 11 pairs massless"], "triplet_exchange": [P, ONE, "nu", ""], "condensate": DIL}),
    row("65", "triality, net 9", 36, False, "check", {
        "floor": LOW, "proton": z3(), "net_N": [X, ONE, "f91", "9"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, ONE, "f91", "n = 6: six pairs in all 12 characters"], "yukawa": [N, ONE, "f91", "up 0.002"], "joint": [IN, ONE, "f91", "n = 6"],
        "F_zero": [N, ONE, "f91", ""], "triplet_exchange": [P, ONE, "nu", ""], "condensate": DIL}),
    row("B8CDD4279DA2", "B + L - 2Y", 17, True, "wcheck", {
        "floor": LOW, "proton": [P, TWO, "f78", "32 characters"], "net_N": [P, TWO, "f78", "+3"], "D_flat": [P, TWO, "wcheck", ""], "masses": [P, ONE, "pt", ""], "yukawa": [P, ONE, "pt", "in sets that violate F"],
        "higgs": [P, ONE, "pt", "delayed: mu at 11 or later"], "joint": [P, ONE, "pt", "without F"], "F_zero": [IN, EX, "tb", "n = 7, single-component Higgs pairs; 316 solved vacua always leave a massless pair (b8w)"],
        "forces": [P, ONE, "pt", "one loop, set F_masses: eps, m_S and one d; that set lacks Yukawas. Walked vacua miss by 0.9 to 3.1 (b8w)"], "neutrinos": [N, ONE, "b8w", "170 eV to 49 GeV"], "triplet_exchange": [P, ONE, "pt", ""], "condensate": [X, ONE, "b8h", "none with the Z3"]}),
    row("B8CDD4279DA2", "no symmetry, protected H_u", 17, True, "wcheck", {
        "floor": DU, "proton": [N, ONE, "zero", "udd and QLd at 0 or 1 vevs in the set found"], "F_zero": [N, ONE, "zero", "6 to 29 F equations with one term, W to degree 6"], "D_flat": [P, ONE, "zero", "all hidden generators"], "masses": [P, ONE, "zero", "by selection rules"], "yukawa": [P, ONE, "zero", ""], "higgs": [P, ONE, "zero", "protected at every order"], "joint": [P, ONE, "zero", "32 vevs"]}),
    row("9096D4D703C8", "triality, net 0", 17, False, "wcheck", {
        "floor": LOW, "proton": z3(), "net_N": [P, EX, "tb", "0"], "D_flat": [P, ONE, "tb", "all generators"], "masses": [P, ONE, "tb", "order 10; impossible to 9"], "yukawa": [P, ONE, "tb", "tau 5e-7"], "higgs": [P, ONE, "tb", "delayed: mu at 8 vevs"],
        "joint": [P, ONE, "tb", "sets A and B, 33 fields"], "F_zero": [B, ONE, "tb", "necessary condition holds for W cut at 8, 9, 10; not solved"], "forces": [N, ONE, "ah", "four chosen; set A misses by 3.4"], "neutrinos": [N, HEU, "ah", ""],
        "triplet_exchange": [P, ONE, "nu", ""], "condensate": [X, ONE, "ah", "none with triality"]}),
    row("C14C91A0588D", "triality", 16, False, "wcheck", {
        "floor": LOW, "proton": z3(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, EX, "tb", "n = 10: H_u 73.2"], "yukawa": [B, ONE, "aw", ""], "joint": [IN, EX, "tb", "n = 10"], "F_zero": [IN, EX, "tb", "n = 10"],
        "forces": [N, ONE, "ah", "five chosen"], "triplet_exchange": [P, ONE, "nu", ""], "condensate": [X, ONE, "ah", ""]}),
    row("C14C91A0588D", "B + L - 2Y", 16, False, "wcheck", {
        "floor": LOW, "proton": z3("(29 characters)"), "net_N": [P, ONE, "f91", "+3"], "D_flat": [P, ONE, "aw", ""], "masses": [B, ONE, "ah", "all pairs by 4 vevs"], "F_zero": [N, ONE, "aw", "one vacuum to degree 8 with d and e pairs almost massless"],
        "forces": [N, ONE, "ah", "miss 2.2 with three chosen"], "triplet_exchange": [P, ONE, "nu", ""], "condensate": [X, ONE, "ah", ""]}),
    row("C14C91A0588D", "no symmetry, protected H_u", 16, False, "wcheck", {
        "floor": DU, "proton": [N, ONE, "zero", "udd and QLd at 0 or 1 vevs in the set found"], "F_zero": [N, ONE, "zero", "6 to 29 F equations with one term, W to degree 6"], "D_flat": [P, ONE, "zero", "all hidden generators"], "masses": [P, ONE, "zero", "by selection rules"], "yukawa": [P, ONE, "zero", ""], "higgs": [P, EX, "zero", "protected at every order"], "joint": [P, ONE, "zero", "55 vevs"]}),
    row("36ABA3070535", "triality", 17, False, "wcheck", {
        "floor": LOW, "proton": z3(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, TWO, "ah", "n = 8: one L with the H_u of the top"], "yukawa": [B, ONE, "aw", ""], "joint": [IN, TWO, "ah", "n = 8"], "F_zero": [N, ONE, "f91", ""],
        "forces": [N, ONE, "ah", "five chosen"], "triplet_exchange": [P, ONE, "nu", ""], "condensate": [X, ONE, "ah", ""]}),
    row("551D40AD725A", "matter parity", 18, True, "wcheck", {
        "floor": DU, "proton": par(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, TWO, "wt", ""], "masses": [P, ONE, "wt", ""], "yukawa": [P, TWO, "wt", "walked point, rank 3"], "higgs": [P, EX, "wt", "protected at every order (another set)"],
        "joint": [N, ONE, "mu", "protected sets miss up quarks; delayed: mu at 7 at the latest"], "F_zero": [N, TWO, "wt", "solved only to degree 6; top lost at degree 7"], "forces": [N, TWO, "wt", "four chosen (eps, m_S, octet, weak triplet)"], "triplet_exchange": [N, ONE, "wt", "about 20/M_s"]}),
    row("B565D9970A05", "matter parity", 15, False, "wall", {
        "floor": DU, "proton": par(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, ONE, "f91", ""], "masses": [P, ONE, "wt", ""], "yukawa": [B, ONE, "f91", "ceiling rank 3"], "higgs": [P, EX, "wt", "protected at every order"], "joint": [N, ONE, "wt", "rank missing"],
        "F_zero": [N, ONE, "f91", "solved to degree 6 with three or more light d"], "forces": [N, ONE, "wt", "four chosen"], "triplet_exchange": [P, ONE, "wt", "absent to 4 vevs in 4 of 5 sets"]}),
    row("BA989B046878", "matter parity", 18, True, "wall", {
        "floor": DU, "proton": par(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, ONE, "f91", ""], "masses": [N, ONE, "f91", "Q and (3,2,5/6) pairs massless"], "yukawa": [IN, ONE, "f91", "n = 6: up rank 2 at most"], "higgs": [P, ONE, "f91", "mu absent to 7 vevs"],
        "joint": [IN, ONE, "f91", "n = 6"], "F_zero": [B, ONE, "f91", "term by term to degree 6"], "forces": [N, ONE, "f91", ""]}),
    row("2AD64AE1B09D", "order-3 R symmetry", 14, False, "wcheck", {
        "floor": DU, "proton": [B, ONE, "wp", "exact only while the gravitino is massless"], "D_flat": [P, EX, "wp", "31 vevs"], "masses": [P, ONE, "wp", "six vevs"], "yukawa": [N, ONE, "wp", "(1, 2, 2) protected, (2, 3, 2) delayed"], "higgs": [P, EX, "wp", "protected at every order"],
        "joint": [N, ONE, "wp", ""], "F_zero": [IN, ONE, "wp", "n = 6 together with the protected H_u"], "forces": [N, ONE, "wp", "more than four chosen"], "triplet_exchange": [P, ONE, "wp", ""]}),
    row("847A0ABC2637", "triality", 14, False, "wall", {
        "proton": z3(), "net_N": [P, ONE, "f91", "0 in some characters"], "D_flat": [P, TWO, "lr", "published sets, without triality"], "masses": [IN, ONE, "wp", "n = 6: one d with triality"], "yukawa": [N, ONE, "lv", "charged leptons massless"],
        "higgs": [P, TWO, "lr", "protected at every order, without triality"], "joint": [IN, ONE, "wp", "n = 6"], "F_zero": [N, ONE, "lv", ""], "forces": [N, TWO, "lr", "0.5 one loop, 0.9 two loops"], "forces_free": [P, ONE, "f91", "only with a light e-type vector"],
        "triplet_exchange": [N, ONE, "lv", "dimension 4 in the published sets"]}),
    row("0:2:1", "late SU(2)_R", 15, False, "lr", {
        "proton": [X, ONE, "f91", "no protective Z3; dimension 4 in the published set"], "D_flat": [P, TWO, "lr", ""], "masses": [P, ONE, "lv", "one d only through v_R"], "yukawa": [P, ONE, "lv", "(3, 3, 3)"], "higgs": [P, TWO, "lr", "protected at every order"],
        "joint": [P, ONE, "lv", "with that d at v_R"], "F_zero": [N, ONE, "lv", "generic test to degree 7"], "forces": [N, TWO, "lr", "fits only with eps >= 0.3; D = 0 allows 0.09 and then misses by 1.2"], "forces_free": [P, TWO, "lr", "with the vector"], "triplet_exchange": [N, ONE, "lv", ""], "condensate": DIL}),
    row("E62FC0CF2572", "B + L - 2Y, net +3", 12, False, "wall", {
        "floor": LOW, "proton": z3("(36 characters)", "w2f"), "net_N": [P, ONE, "w2f", "+3"], "D_flat": [P, TWO, "lean", "the Z3 survives the breaking of the weak SU(3)"], "masses": [P, ONE, "w2j", "with the necessary F condition"], "yukawa": [B, ONE, "w2c", "rank 3 by 8 vevs"],
        "higgs": [P, ONE, "w2j", "delayed: mu absent to 6 vevs"], "joint": [IN, ONE, "w2j", "n = 6: up rank 3 needs 7. Orders 7 and 8 not run"], "F_zero": [B, ONE, "w2j", "necessary condition, W to degree 6"], "triplet_exchange": [P, ONE, "w2f", "forbidden by the Z3"], "condensate": [B, ONE, "lean", "one SU(2), no race"]}, "w2f"),
    row("F7127FEAD9A5", "B + L - 2Y, net +3", 14, False, "wall", {
        "floor": LOW, "proton": z3("", "w2f"), "net_N": [P, ONE, "w2f", "+3 or 21"], "D_flat": [P, TWO, "lean", ""], "masses": [IN, ONE, "w2c", "n = 8: one e pair"], "joint": [IN, ONE, "w2c", "n = 8"], "triplet_exchange": [P, ONE, "w2f", ""]}, "w2f"),
    row("5FFD60EB0115", "triality", 20, False, "wall", {
        "floor": DU, "proton": [X, EX, "lean", "no character lets every extra e-type vector get a mass"], "net_N": [X, ONE, "w2f", "27"], "D_flat": [X, EX, "lean", "with the Z3"], "joint": [X, EX, "lean", ""]}, "w2f"),
    row("E7640B694C90", "none chosen", 13, True, "wide2", {
        "spectrum": [P, ONE, "wide2", "second engine running"], "floor": "force rule only", "D_flat": [B, ONE, "wide2", "Cartan part only"]}, "wide2"),
    row("FB6C0481D80E", "none chosen", 13, True, "wide2", {
        "spectrum": [P, ONE, "wide2", "second engine running"], "floor": "force rule only", "D_flat": [B, ONE, "wide2", "Cartan part only"]}, "wide2"),
    row("7F5B675CA9CA", "B + L - 2Y, net +3", 16, False, "wall", {
        "floor": LOW, "proton": z3("(one character)"), "net_N": [P, ONE, "f91", "+3"], "D_flat": [P, ONE, "f91", ""], "masses": [P, ONE, "wp", "six vevs"], "yukawa": [B, ONE, "wp", "(3, 3, 3) with everything on; best set (3, 1, 2)"],
        "higgs": [P, ONE, "wp", "delayed: absent to 6 vevs"], "joint": [N, ONE, "wp", "best set (3, 1, 2)"], "triplet_exchange": [P, ONE, "wp", ""]}),
    row("EE9FA312E5A0", "B + L - 2Y, net +3", 17, False, "wall", {
        "floor": LOW, "proton": [B, ONE, "f91", "D = 0 rests on a test that skips vectors with hypercharge (lean)"], "net_N": [P, ONE, "f91", "+3"], "D_flat": [B, ONE, "lean", "hypercharged vectors to be checked"], "masses": [IN, ONE, "aw", "n = 8: one L with the H_u of the top"],
        "yukawa": [B, ONE, "aw", ""], "joint": [IN, ONE, "aw", "n = 8"], "triplet_exchange": [P, ONE, "nu", ""]}),
    row("C4FEBEC13A70", "B + L - 2Y, net +3", 18, False, "wall", {
        "floor": LOW, "proton": z3(), "net_N": [P, ONE, "f91", "+3"], "D_flat": [P, ONE, "f91", ""], "masses": [IN, ONE, "aw", "n = 8: d and e"], "yukawa": [B, ONE, "aw", ""], "joint": [IN, ONE, "aw", "n = 8"], "triplet_exchange": [P, ONE, "nu", ""]}),
    row("0D0A9B9832EE", "matter parity", 16, False, "wall", {
        "floor": DU, "proton": par(), "net_N": [P, ONE, "f91", "0"], "D_flat": [P, ONE, "pc", ""], "masses": [P, ONE, "pc", ""], "yukawa": [P, ONE, "pc", "rank 3 within 7 vevs"], "higgs": [P, ONE, "pc", "delayed: mu absent to 10 vevs"],
        "joint": [P, ONE, "pc", ""], "F_zero": [B, ONE, "pc", "necessary condition, W to degree 6; not solved"]}),
    row("0EF54B38C4FD", "matter parity", 13, False, "wall", {
        "floor": DU, "proton": par("w2f"), "net_N": [P, ONE, "w2f", "0"], "D_flat": [P, ONE, "w2f", ""], "masses": [B, ONE, "w2j", "joint problem feasible"], "yukawa": [B, ONE, "w2j", ""], "higgs": [B, ONE, "w2j", "mu absent to 6 vevs"], "joint": [B, ONE, "w2j", ""],
        "F_zero": [B, ONE, "w2j", "necessary condition, W to degree 6"]}, "w2f"),
    row("F73D172E8E3C", "matter parity", 13, False, "wall", {
        "floor": DU, "proton": par("w2f"), "net_N": [P, ONE, "w2f", "0"], "D_flat": [P, ONE, "w2f", ""], "masses": [B, ONE, "w2s", "joint problem feasible in most classes"], "yukawa": [B, ONE, "w2s", ""], "higgs": [B, ONE, "w2s", "mu absent to 6 vevs"], "joint": [B, ONE, "w2s", ""],
        "F_zero": [B, ONE, "w2s", "necessary condition, W to degree 6"]}, "w2f"),
    row("A6 (1, 2), Z3 x Z6", "matter parity", None, None, "zs", {
        "spectrum": [P, ONE, "zs", "with fractional pairs"], "sm_factor": NT, "pairs": NT, "proton": [X, ONE, "zy", "parity only; QQQL from order 2 or 3"], "D_flat": [P, ONE, "zy", ""], "masses": [P, ONE, "zy", "V1, V2 by 11 vevs"], "yukawa": [N, ONE, "zy", "y_t 0.002 to 0.012"],
        "higgs": [N, ONE, "zy", "the light H_u is not the one of the top"], "joint": [N, ONE, "zy", ""], "F_zero": [P, ONE, "zy", "F = D = W = 0 to degree 12"], "forces": [N, ONE, "zt", "two chosen masses, eps and m_S"], "forces_free": [P, ONE, "zt", ""], "condensate": [X, ONE, "zd", "the hidden SU(2) must break"]}, "zy"),
    row("28:684, det 192", "not chosen", None, None, "d28", {
        "sm_factor": NT, "pairs": NT, "D_flat": [P, ONE, "d28", ""], "masses": [P, ONE, "d28", "without the top"], "higgs": [N, ONE, "d28", "with top and masses impossible for a pure H_u; mixtures open"], "joint": [N, ONE, "d28", "same"]}, "d28"),
    row("content 16 of z6ii-rest", "Z2 for the Higgs", None, None, "z6c", {
        "sm_factor": NT, "pairs": NT, "D_flat": [P, ONE, "z6f", ""], "masses": [P, ONE, "z6f", "a hidden SU(2) stays"], "yukawa": [N, ONE, "z6f", "two heavy families"], "higgs": [P, ONE, "z6f", "protected only with that SU(2)"], "joint": [N, ONE, "z6f", ""],
        "forces": [N, ONE, "z6f", "natural miss 6.1 to 8.0"]}, "z6f"),
]


def order(r, skip=()):
    lv = [r["cells"][t][0] for t in CORE if t not in skip]
    cl = "C" if X in lv else "B" if IN in lv else "A"
    return cl, -lv.count(P), -lv.count(B), r["cells"]["pairs"][0] if isinstance(r["cells"]["pairs"][0], int) else 99


VIEWS = (("strict", ()), ("proton_by_size", ("proton",)))


def main():
    for r in ROWS:
        for t, c in r["cells"].items():
            if c[0] != T and (c[1] is None or c[2] not in REF):
                raise ValueError((r["content"], t, c))
        for tag, skip in VIEWS:
            o = order(r, skip)
            lv = {t: r["cells"][t][0] for t in CORE if t not in skip}
            r[tag] = {"class": o[0], "pass": -o[1], "bounds": -o[2], "not_tested": [t for t, v in lv.items() if v == T], "lacks": [t for t, v in lv.items() if v in (N, IN, X)]}
    refs = {k: {"branch": "opus-5.5-high/" + b, "sha": s, "file": "agents/opus-5.5-high/" + f} for k, (b, s, f) in REF.items()}
    out = {"tests": TESTS, "core": CORE, "references": refs, "cell": ["level", "evidence", "reference", "note"], "rows": ROWS}
    (DATA / "scoreboard.json").write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")
    for tag, skip in VIEWS:
        print("\n" + tag)
        for r in sorted(ROWS, key=lambda r: order(r, skip)):
            print(*order(r, skip), r["content"], "|", r["scenario"], "| lacks", *r[tag]["lacks"], "| not tested", *r[tag]["not_tested"])
    sign = {P: "✔", B: "○", N: "✘?", IN: "✘n", X: "✘", T: "·"}
    print("\n| contenido | escenario | pares | " + " | ".join(CORE) + " |")
    for r in sorted(ROWS, key=lambda r: order(r, ("proton",))):
        print(f"| {r['content']} | {r['scenario']} | {r['cells']['pairs'][0]} | " + " | ".join(sign[r["cells"][t][0]] for t in CORE) + " |")


if __name__ == "__main__":
    main()
