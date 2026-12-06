"""Wave 25 E-cosmo reproduce step (gate v2.9; decisions D57 to D124).

Scope so far:
  - strict reading of the pinned gates v2.8 and v2.9: sha256 pin, ASCII, no duplicate keys, no
    non-finite constants, every JSON number read as a decimal (Decimal);
  - Rule E: the exact sign of s - (x + sqrt(A) + sqrt(B)) for rational s, x, A and B (Fraction);
  - Rule B: the radicands of every boundary reference, from the NuFIT 6.0 box constants quoted in
    the gate's own rule text, checked against the splittings the gate writes;
  - T31 (the NO 0.0225 probe brackets), T32 (the six v2.8 edges) and T33 (the three v2.9 edges):
    certified 41-place brackets, irrationality, the in-box label from evaluation rules 1 to 8,
    and the in-box and outside neighbours;
  - the point labels of the box fixtures and the subregion probes (rules 1 to 8, exact);
  - T34: the footprint of the candidate edges against the reference list, and the printed bound with its
    rounded-down form and own-lightest reading (D61);
  - the T32 and T33 pair counts (218 and 232) under the gate's own definition, with the exact and
    joint readings beside them (D58), with the readings named in D62; the gate's builder signed off the raw
    count as intended (@calcite, #4803, D66);
  - T28: the joint rule on the twelve joint fixtures and on I38, and the joint guard on lightest_lo
    (I42 is the only joint that the guard on lightest_hi changes, M34) (D60);
  - T17: the interval rule on I01 to I18 (rules.interval, steps (i) to (iii); D73). An interval wholly outside the box
    is FAIL_OSC; one that straddles an edge or the floor is UNRESOLVED_INTERVAL and is not clipped; one inside takes
    the point label at both ends when the two labels agree. Joints in that range go through rules.joint;
  - T24: the ten straddling intervals of the gate's list read UNRESOLVED_INTERVAL and none is clipped (the clip control
    is M33, which moves I11, I12 and I19); each subregion probe gives its stated verdict under the reference and lies
    inside its parent (D74);
  - T25: the M15 flip set, the v2.1 contact rule restored in full: the rows and interval fixtures whose label changes
    are computed, not written into the gate (D75); M15 is checked against the pinned v2.1 gate's rules 4 to 7;
  - T14: the seven flags of each row follow the strict rule (rules.flags: set when sum_eV is strictly above the
    threshold; no label reads a flag); R24 to R27 carry the boundary pairs 0.126 and 0.1261, 0.177 and 0.1771, off at
    the threshold and on one step above; the non-strict reading of the two named flags (the gate's M14) changes
    exactly R24 and R26 (D76);
  - T21: the four sum-only floors (rules.sum_only_floors) at lightest mass 0: F60 is a strict lower bound within 1e-60,
    and each 24-place bracket satisfies L24 < F <= H24 by Rule E (H24 = L24 + 1e-24); the box sums B17 to B24 and the
    interval sums I20 to I31 are the points of these brackets, with no lightest mass (D77);
  - T22: the reported values (D78): each sum-only floor is shown as its certified 60-place truncation, each box edge
    of derived_expected.box_edges_decimal as its certified nearest 41-place value, and each threshold as its exact
    60-place decimal; every shown value equals the gate's report string, and the M30 control (the same values shown
    from their binary64 nearest values) fails;
  - input checks at every entry point, before any label (gate step 1; D63): TypeError for a binary64
    number or a bool; ValueError for a negative, non-finite or non-decimal value, for an unknown ordering,
    cosmology or guard bound, and for the 3x guard;
  - T6 (D91): the gate's input battery, as a check: each input the gate names (a bool, a binary64 number, NaN, +inf,
    -inf, a non-decimal string, a negative value) raises the exception type and the message its guard gives at each entry
    point, the rules of T6 raise, and the gate's B16 and I18 raise as the gate expects;
  - T16 (D95): the numerics, as a check: the gate's thresholds and point numbers are Decimal or string spellings that read as
    exact rationals, and a binary64 sum or lightest mass raises TypeError at the label entry point, before any rule runs;
  - joint_outcome reads the four fixture numbers before its try (D65): a string that does not parse stops the
    check, and is never recorded as the RAISE label that I18, I34, I38, I39 and I40 expect;
  - M43 to M48 as live negative controls: each mutant is applied in memory and must be caught by
    the check that the gate names for it.
  - T31_partition (D102; a kill check from D104 on calcite #8709): calcite's partition invariant (board 2494, D53) for the
    straddles I19 and I43 on the v2.8 gate, with the cells, the 14 subregion probes and the 20 single inclusion flips. It
    kills M1, M2, M4, M8, M15 and M19, the six mutants it measures.
  - T31_handoff (D103; a kill check from D105 on calcite #8813): the handoff carries each boundary of the v2.8 and v2.9
    gates by reference (D50), never as a decimal: each record equals its gate entry, rebuilds its radicands and certified
    bracket, and no bracket or long decimal appears in the handoff. It kills M5 and M24, the two mutants it measures.

Outside this work (later slices): none (M1 to M48 are registered; M14 was registered at D124, calcite #12306).

Exactness: verdicts use fractions.Fraction only. Decimal reads the gate's strings and places a
bracket, and a bracket is used only when Rule E certifies it. Importing this module writes nothing.
"""
import contextvars
import functools
import hashlib
import json
import math
import pathlib
import re
from dataclasses import dataclass
from decimal import ROUND_FLOOR, ROUND_HALF_EVEN, Decimal, localcontext
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
GATE28_PATH = HERE / "design_gate_v2_8.json"
GATE21_PATH = HERE / "design_gate_v2_1.json"
GATE29_PATH = HERE / "design_gate_v2_9.json"
OUTPUT_PATH = HERE / "results" / "reproduce_v2_slice1.json"
PIN28 = "befaacb76bb10dc9447afd39eb4b95f696d9d2ae6241f85c35604986b3556d27"
PIN21 = "f8f606d0690e1cc8fce12efcc4d00fa78c908f0c1921c7a7a37efad15f5ef417"
PIN29 = "b0451d7e6d19b637c3ad623e7aff8e8bd3e7d59be6cafd5bc76bf18dcabbb730"

PLACES = 41
GRID = Fraction(1, 10 ** PLACES)
SIXTY = Fraction(1, 10 ** 60)
NEAR = Fraction(1, 10 ** 12)          # T34 near-tie tolerance, eV
MIN_GAP = Fraction(16305, 10 ** 8)    # 1.6305e-4 eV, the T34 claim for non-footprint edges
ROUNDED_DOWN_GAP = Fraction(16304, 10 ** 8)   # the exact minimum truncated to five significant digits (D61)
T34_READING = "own-lightest: each edge is compared with the fixture sums at its own lightest mass (D61)"
PAIR_READING = ("sum fields at their own lightest mass; sum-only fields at the NO and IO floors; I35 at its own mass "
                "as a fixed interval, the same counts as a joint (D62); raw keeps every pair, and exact drops the four "
                "pairs of I38, the one raising interval (kind interval, gate line 1396): two sums at each of "
                "S_min(NO, 0.0225) and S_max(NO, 0.0225) (D64); the gate's builder, @calcite, names the raw count as the "
                "intended one, 218 and 232, and exact as its restriction to non-raising fixtures (#4803, D66)")
ZERO = Fraction(0)
RAISE = "RAISE_ValueError"

# NuFIT 6.0 IC24 with SK-atm, 3 sigma, eV^2: the numbers quoted in rules.box_range of the gate.
A_LO, A_HI = Fraction("0.0000692"), Fraction("0.0000805")
B_LO, B_HI = Fraction("0.002451"), Fraction("0.002578")
C_LO, C_HI = Fraction("0.002421"), Fraction("0.002547")
# Best-fit splittings, eV^2: the numbers quoted in rules.sum_only_floors of the gate.
A_BEST, B_BEST, C_BEST = Fraction("0.0000749"), Fraction("0.002513"), Fraction("0.002484")
# M5 (D85): the NuFIT 6.0 IC19 best fits without SK-atm, eV^2 (design_gate.json, sources.nufit6.IC19_noSKatm). The
# central floors read them only while the IC19 switch of the run is set, which run_checks sets for the M5 run and
# nothing else does (D88).
B_IC19_BEST, C_IC19_BEST = Fraction("0.002534"), Fraction("0.002510")
# The module pair: what a direct reader sees outside a run. run_checks does not write it (D88).
CENTRAL_IC19 = False
# M6 (D86): the central floors read as A + B, with no square roots. run_checks sets the linear switch for the M6 run only.
CENTRAL_LINEAR = False
# D88: the (IC19, linear) pair of the run_checks call in progress, held per context. A nested or overlapping call cannot
# change the pair of the run it sits inside, because each context has its own value. None outside a run.
_FLOOR_MODE = contextvars.ContextVar("e_cosmo_floor_mode", default=None)
# D89: the M8 ordering swap of the run in progress, False outside a run. run_checks sets it for the M8 run only.
_ORDERING_SWAP = contextvars.ContextVar("e_cosmo_ordering_swap", default=False)
# D90: the M9 switch of the run in progress: each DE fixture is classified with the LCDM cosmology. False outside a
# run. run_checks sets it for the M9 run only.
_DE_LCDM = contextvars.ContextVar("e_cosmo_de_lcdm", default=False)
# D91: the M10 switch of the run in progress: checked_input lets a bool and a NaN through. False outside a run.
# run_checks sets it for the M10 run only.
_LAX_GUARDS = contextvars.ContextVar("e_cosmo_lax_guards", default=False)
# D92: the M11 switch of the run in progress: a MARGINAL_OSC verdict is given survival credit, that is the survival
# verdict of its cosmology (SURVIVES_OSC_LCDM for LCDM, UNRESOLVED_DE for DE). False outside a run; run_checks sets it
# for the M11 run only.
_MARGINAL_CREDIT = contextvars.ContextVar("e_cosmo_marginal_credit", default=False)
# D93: the M12 switch of the run in progress: the two kill comparisons of label are non-strict, so a sum equal to the
# kill sum, and a lightest mass equal to the kill lightest, are killed. False outside a run; run_checks sets it for M12.
_NONSTRICT_KILL = contextvars.ContextVar("e_cosmo_nonstrict_kill", default=False)
# D94: the M15 switch of the run in progress: label reads contact as "v21" for every caller, so no contact branch is
# taken: an exact survival edge survives, and an exact lightest kill edge is not UNRESOLVED_CONTACT. False outside a run;
# run_checks sets it for the M15 run only.
_V21_CONTACT = contextvars.ContextVar("e_cosmo_v21_contact", default=False)
# D95: the M16 switch of the run in progress: checked_input accepts a finite binary64 number as its binary64 value, and
# refuses nothing else new. False outside a run; run_checks sets it for the M16 run only.
_BINARY64_INPUTS = contextvars.ContextVar("e_cosmo_binary64_inputs", default=False)
# D95: the type of a binary64 number (the type of 1.0), read by the M16 guard in checked_input.
BINARY64_TYPE = type(1.0)
# D98: the M17 switch of the run in progress (scope from calcite #8116). classify_joint reads an unequal-bounds joint by
# corner_consensus: each of its four raw corners is read by label with box=False, the lightest-mass box step removed for
# that call only; a corner below 3 x its lightest mass is skipped, and the joint is their common label or
# UNRESOLVED_INTERVAL, with no hull check. False outside a run; run_checks sets it for the M17 run only.
_CORNER_CONSENSUS = contextvars.ContextVar("e_cosmo_corner_consensus", default=False)
# D99: the M19 switch of the run in progress (scope from calcite #8263: the global point-label reading). label skips the
# lightest-mass box step for every call in the run, including the boundary-reference callers. The interval rule already
# applies the same box edges before its endpoint labels (classify_interval), so the interval verdicts do not move. The 3x
# guard, the sum-only floor and the input guards are unchanged. False outside a run; run_checks sets it for the M19 run only.
_POINT_BOXFREE = contextvars.ContextVar("e_cosmo_point_boxfree", default=False)
# D100: the M18 switch of the run in progress (scope from calcite #8375, which confirms the #8134 preflight). After the
# interval validation and the upper 3x guard, a fixed-lightest interval reads its endpoints max(sum_lo, 3 x lightest) and
# sum_hi with the lightest-mass box step off, so the fixed-lightest box-range checks are removed. The sum-only path is
# unchanged. False outside a run; run_checks sets it for the M18 run only.
_INTERVAL_BOXFREE = contextvars.ContextVar("e_cosmo_interval_boxfree", default=False)
# D106: the M20 switch of the run in progress (scope from calcite #8947): the box-edge and floor comparisons of label,
# classify_interval and classify_joint read the sum and the edge in binary64 (box_sign). The 3x guard, the input checks,
# the cosmology thresholds and the reported values stay exact. False outside a run; run_checks sets it for the M20 run only.
_BINARY64_COMPARE = contextvars.ContextVar("e_cosmo_binary64_compare", default=False)
# D107: the M21 switch of the run in progress (scope calcite #9098): point rule 2 raises a ValueError instead of returning
# FAIL_OSC, for the sum-only rejection below floor_box3 and the fixed-mass rejection outside the closed box. False outside a
# run; run_checks sets it for the M21 run only.
_POINT_RULE2_RAISE = contextvars.ContextVar("e_cosmo_point_rule2_raise", default=False)
# D108: the M22 switch of the run in progress (scope calcite #9789 on e31f9cee): both hull exits of classify_joint are off, so an
# unequal-bounds joint that passes the input checks, the lower-end 3x guard and the equal-bound delegation returns
# UNRESOLVED_INTERVAL. False outside a run; run_checks sets it for the M22 run only.
_JOINT_HULL_OFF = contextvars.ContextVar("e_cosmo_joint_hull_off", default=False)
# D109: the M23 switch of the run in progress (calcite #9921, the gate-order ruling of #9789): a straddling interval takes the
# label of its one in-box endpoint, unclipped, where M33 clips it to the box edge. False outside a run; run_checks sets it for
# the M23 run only.
_STRADDLE_INBOX = contextvars.ContextVar("e_cosmo_straddle_inbox", default=False)
# D110: the M24 switch of the run in progress (calcite #10039: M24 alone, in gate order): the two IO box corners are exchanged in
# box_edge, so S_min takes the upper corner's radicands and S_max the lower corner's. False outside a run; run_checks sets it for
# the M24 run only.
_IO_CORNER_SWAP = contextvars.ContextVar("e_cosmo_io_corner_swap", default=False)
# D111: the M25 switch of the run in progress (calcite #10129: M25 alone, in gate order): the four sum-only floors are compared as
# their v2.3 binary64 literals, as exact decimals (floor_sign and floor_enclosure). False outside a run; run_checks sets it for
# the M25 run only.
_SUM_LITERAL = contextvars.ContextVar("e_cosmo_sum_literal", default=False)
# D112: the M26 switch of the run in progress (calcite #10253: M26 alone, in gate order): every 3x threshold, 3 x lightest, is the
# gate's historical Decimal product at context precision 28, rounded half-even, instead of the exact Fraction (three_x). False
# outside a run; run_checks sets it for the M26 run only.
_DECIMAL_3X = contextvars.ContextVar("e_cosmo_decimal_3x", default=False)
# D113: the M27 switch of the run in progress (calcite #10410: M27 alone, in gate order): on the sum-only branch of classify_interval
# (lightest None), a sum-only straddle of either sum-only floor, S_min(0) or the central floor, by Rule E (sum_lo < floor <= sum_hi),
# returns UNRESOLVED_INTERVAL_STRADDLE, a label the gate names as a defect. False outside a run; run_checks sets it for the M27 run only.
_SUM_STRADDLE_LABEL = contextvars.ContextVar("e_cosmo_sum_straddle_label", default=False)
# D114: the M28 switch of the run in progress (calcite #10603: M28 alone, in gate order): the 3x guards reject a sum equal to
# 3 x lightest as well as a sum below it, at the point (label), the fixed-lightest interval (classify_interval, on sum_hi) and the
# joint (classify_joint, on sum_hi against lightest_lo). The product stays exact. False outside a run; run_checks sets it for the M28
# run only.
_NONSTRICT_3X = contextvars.ContextVar("e_cosmo_nonstrict_3x", default=False)
# D115: the M29 switch of the run in progress (calcite #10781: M29 alone, in gate order): the fixed-lightest interval guard
# (classify_interval) and the joint guard (classify_joint) read sum_lo, not sum_hi, in their 3x comparison. The comparison stays
# strict, and the exact product, the joint's lower-lightest operand and the point guard are unchanged. False outside a run;
# run_checks sets it for the M29 run only.
_SUM_LO_3X = contextvars.ContextVar("e_cosmo_sum_lo_3x", default=False)
# D116: the M31 switch of the run in progress (calcite #10889: M31 alone, in gate order): step (iii) of classify_interval, where the
# point dispositions at sum_lo and sum_hi differ, returns UNRESOLVED_BOUNDARY_OR_STRADDLE (a label the gate names as a defect) instead
# of UNRESOLVED_INTERVAL. Both returns of that clause change, the base return and its M18 copy, and nothing else does. False outside a
# run; run_checks sets it for the M31 run only.
_STEP3_BOUNDARY_LABEL = contextvars.ContextVar("e_cosmo_step3_boundary_label", default=False)
# D117: the M32 switch of the run in progress (calcite #11026: M32 alone, in gate order): the malformed bound checks of classify_interval
# (reversed sum bounds) and of classify_joint (a missing or reversed lightest bound, and reversed sum bounds) return UNRESOLVED_INTERVAL
# instead of raising ValueError. Scalar validation, the point rule, the 3x guards and the well-formed paths are unchanged. False outside a
# run; run_checks sets it for the M32 run only.
_MALFORMED_UNRESOLVED = contextvars.ContextVar("e_cosmo_malformed_unresolved", default=False)
# D118: the M34 switch of the run in progress (calcite #11196: M34 alone on D117 64e442b2): the default joint 3x guard reads lightest_hi
# instead of lightest_lo. The operand only: the diagnostic text, the M34 control (guard_bound "hi") and the rest of classify_joint are
# unchanged. False outside a run; run_checks sets it for the M34 run only.
_JOINT_GUARD_HI = contextvars.ContextVar("e_cosmo_joint_guard_hi", default=False)
# D119: the M35 switch of the run in progress (calcite #11434: M35 alone on D118 4dc3c0b1, option (a)): at lightest mass 0, the min and
# best floors that box_sign reads compare a Fraction sum with the pinned F60 string as an exact constant, not with Rule E. Edge
# arguments, floor_sign, the enclosures, T21, T22, the reporting and the handoff keep Rule E. False outside a run; run_checks sets it
# for the M35 run only.
_F60_DECISION = contextvars.ContextVar("e_cosmo_f60_decision", default=False)
# D120: the M36 switch of the run in progress (calcite #11605: M36 alone on D119 52e90d60, the global label() switch). The two
# in-box survival branches of label, UNRESOLVED_CONTACT and UNRESOLVED_CONVENTION, return SURVIVES_OSC_LCDM instead, for every caller
# of label: point and interval endpoints, exact edges and partition probes. The guards, the floor and box checks, the DE return and
# the strict kill are unchanged. False outside a run; run_checks sets it for the M36 run only.
_BLANKET_SURVIVAL = contextvars.ContextVar("e_cosmo_blanket_survival", default=False)
# D121: the M37 switch of the run in progress (calcite #11710: M37 alone on D120 58ce09ef, the global run-local label() switch). The
# strictly-above-S_max rejection of label's fixed-mass box step, c_hi > 0, is skipped for every caller of label. The lower-edge
# rejection, the open-edge control, the sum-only floor, the input and 3x guards, and the interval classifier's own rejection and
# straddle comparisons are unchanged. False outside a run; run_checks sets it for the M37 run only.
_UPPER_EDGE_UNTESTED = contextvars.ContextVar("e_cosmo_upper_edge_untested", default=False)
# D122: the M40 switch of the run in progress (calcite #11830: option B on D121 f0938655, M40 alone). The two wholly-outside exits of
# classify_interval and the two hull exits of classify_joint return UNRESOLVED_INTERVAL instead of FAIL_OSC, for every caller of those
# functions. The comparisons, the input and 3x guards, the equal-bounds delegation, the straddle and endpoint logic, and M22's switch are
# unchanged. False outside a run; run_checks sets it for the M40 run only.
_OUTSIDE_UNRESOLVED = contextvars.ContextVar("e_cosmo_outside_unresolved", default=False)
# D123: the M41 switch of the run in progress (calcite #11894: option A on D122 07708fa5, M41 alone). The step (ii) straddle return of
# classify_interval returns UNRESOLVED_BOUNDARY_OR_STRADDLE instead of UNRESOLVED_INTERVAL for an interval at a fixed lightest mass with a
# box edge inside it. A sum-only straddle (lightest None) keeps UNRESOLVED_INTERVAL, and so does every other return. False outside a run;
# run_checks sets it for the M41 run only.
_RAW_BOUNDARY_STRADDLE = contextvars.ContextVar("e_cosmo_raw_boundary_straddle", default=False)
# D124: the M14 switch of the run in progress (calcite #12306: option A on D123 5689ee78, M14 alone, T14 only). strict_flags sets
# the two named flags, M14_FLAGS, at or above their threshold instead of strictly above it, in both the per-row and the boundary
# evaluations of check_T14. Every other flag and the ordinary strict rule are unchanged. False outside a run; run_checks sets it for
# the M14 run only.
_NONSTRICT_FLAGS = contextvars.ContextVar("e_cosmo_nonstrict_flags", default=False)
OTHER_ORDERING = {"NO": "IO", "IO": "NO"}

BOX_TEXT = ("[6.92, 8.05] x 1e-5", "[2.451, 2.578] x 1e-3", "[2.421, 2.547] x 1e-3")
CENTRAL_TEXT = ("NO: a 7.49e-5, b 2.513e-3", "IO: c 2.484e-3, a 7.49e-5")
CONSTANTS = {"a_lo": A_LO, "a_hi": A_HI, "b_lo": B_LO, "b_hi": B_HI, "c_lo": C_LO, "c_hi": C_HI}
LABEL_IN_TEXT = re.compile(r"\b(SURVIVES_OSC_LCDM|UNRESOLVED_CONVENTION|UNRESOLVED_CONTACT|MARGINAL_OSC|FAIL_OSC)\b")
PLAIN_NUMBER = re.compile(r"[0-9]+(?:\.[0-9]+)?(?:/[0-9]+)?\Z")
DECIMAL_STRING = re.compile(r"[0-9]+(?:\.[0-9]+)?\Z")   # gate step 1: digits with an optional fraction part only
ORDERINGS = ("NO", "IO")
COSMOLOGIES = ("LCDM", "DE")
GUARD_BOUNDS = ("lo", "hi")
CONTACTS = ("gate", "v21")   # gate: the v2.9 contact rule; v21: M15, the v2.1 rule with no contact branch (D75)

# name -> (kind, target). "drop" removes the reference; "open" makes the edge a FAIL at equality, and a tuple target
# opens each name in it (M38, D79); "centre" makes a sum equal to a central floor MARGINAL_OSC (M42, D79); "render" (M30, D78)
# shows the reported values as binary64 values, and its target names what is shown.
# "interval" (M13, D80) skips the endpoint comparison of step (iii) in classify_interval; "clip" (M33, D80) clips
# each fixed-lightest straddle to its closed box edge before T24 classifies it.
# "kill" (M1, D81) sets the kill sum equal to the survival edge, with no buffer; every reader of th sees it.
# "survival" (M2, D82) sets the survival edge equal to the kill sum, with no buffer; every reader of th sees it.
# "lightest" (M3, D83) drops the lightest-mass kill and lightest-mass contact predicates in label(); every reader of th
# sees it.
# "kill_value" (M4, D84) sets the kill sum of both orderings to the degenerate 0.0642 eV bound, with no buffer; its target
# is the bound, and every reader of th sees it.
# "ic19" (M5, D85) reads the central floors from the IC19 best fits for that run only: run_checks sets the IC19 switch
# of the run (D88), and central_edge reads it, so every reader of a central floor sees it.
# "linear" (M6, D86) reads the central floors as A + B, with no square roots, for that run only: run_checks sets the
# linear switch of the run (D88), and floor_sign, floor_enclosure and floor_truncation read it, so every reader of a
# central floor sees it. The radicands are unchanged, so check_rule_b, which reads them, does not fire.
# "flag" (M7, D87) moves the flag_fc_0p053 threshold to the target for check_T14 only. No label reads a flag, so only
# the flag record of R02 and R28 changes.
# "swap" (M8, D89) classifies each fixture with the other ordering's edges and thresholds, for that run only: run_checks
# sets _ORDERING_SWAP, and the fixture entry points read it through dispatch_ordering. The box edges, the floors and the
# T21 and T22 readers are not fixtures, so they are not swapped.
# "de_lcdm" (M9, D90) classifies each DE fixture with the LCDM cosmology, so it meets the LCDM ceilings (the kill sum and
# the survival edge of its ordering) instead of UNRESOLVED_DE. run_checks sets _DE_LCDM for the M9 run only, and the
# fixture entry points read it through dispatch_cosmology. The box and central-floor checks come before the DE branch of
# label, so B14, R13, R28 and R29 keep their labels.
# "lax" (M10, D91) lets a bool and a NaN through checked_input, as 1 or 0 and as 0, for that run only: run_checks sets
# _LAX_GUARDS, and T6 fails on each battery input that gets through.
# "marginal" (M11, D92) gives each MARGINAL_OSC verdict survival credit (SURVIVES_OSC_LCDM for LCDM, UNRESOLVED_DE for
# DE), for that run only: run_checks sets _MARGINAL_CREDIT, and label reads it, so every reader of label sees it.
# "nonstrict" (M12, D93) makes the two kill comparisons of label non-strict for that run only: a sum equal to the kill sum,
# and a lightest mass equal to the kill lightest, are KILLED_OSC_95. run_checks sets _NONSTRICT_KILL, and label reads it.
# "v21" (M15, D94) restores the v2.1 contact rule in full for that run only: run_checks sets _V21_CONTACT, and label
# reads it, so every reader of label sees it: an exact survival edge survives, and an exact lightest kill edge is not
# UNRESOLVED_CONTACT.
# "binary64" (M16, D95) accepts a finite binary64 number in checked_input as its binary64 value, Fraction(value), for that
# run only: run_checks sets _BINARY64_INPUTS, and T6 and T16 fail on each binary64 input that gets through.
# "corner_joint" (M17, D97; scope D98, calcite #8116) reads an unequal-bounds joint from its four raw corners, each with the
# lightest-mass box step removed (label box=False), a corner below 3 x its lightest mass skipped, and no hull check
# (_CORNER_CONSENSUS), for that run only. The point rule is unchanged: the point-box change is M19.
# "interval_box" (M18, D100; scope calcite #8375) removes the fixed-lightest box-range checks of classify_interval: after the
# validation and the upper 3x guard, a fixed-lightest interval reads max(sum_lo, 3 x lightest) and sum_hi with the box step
# off, for that run only (_INTERVAL_BOXFREE). The sum-only path is unchanged.
# "binary64_box" (M20, D106; scope calcite #8947) reads the box-edge and floor comparisons of label, classify_interval and
# classify_joint in binary64 for that run only (_BINARY64_COMPARE, read by box_sign): each sum and each edge is a binary64
# number, and an edge is x + sqrt(A) + sqrt(B) in binary64 arithmetic. The 3x guard, the input checks, the cosmology
# thresholds and the reported values stay exact.
MUTANTS = {
    "M43": ("drop", "S_min(IO, 0.0225)"),
    "M44": ("drop", "S_max(NO, 0.022)"),
    "M45": ("drop", "S_max(IO, 0.0225)"),
    "M46": ("open", "S_min(IO, 0.0225)"),
    "M47": ("open", "S_max(NO, 0.022)"),
    "M48": ("open", "S_max(IO, 0.0225)"),
    "M30": ("render", "reported values (T22)"),
    "M38": ("open", ("NO box3 floor", "IO box3 floor", "S_min(NO, 0.0225)")),
    "M39": ("open", "S_max(NO, 0.0225)"),
    "M42": ("centre", "NO central floor, IO central floor"),
    "M13": ("interval", "compare_ends=False"),
    "M33": ("clip", "straddles clipped to the closed box"),
    "M1": ("kill", "kill_sum set equal to the survival edge, no buffer"),
    "M2": ("survival", "survival edge set equal to the kill sum, no buffer"),
    "M3": ("lightest", "lightest-mass kill and lightest-mass contact predicates dropped"),
    "M4": ("kill_value", "0.0642"),
    "M5": ("ic19", "central floors from the IC19 best fits: NO b 2.534e-3, IO c 2.510e-3"),
    "M6": ("linear", "central floors without square roots: NO a + b, IO c + (c - a)"),
    "M7": ("flag", "0.0588"),
    "M8": ("swap", "NO and IO labels swapped at the fixture dispatch"),
    "M9": ("de_lcdm", "DE fixtures classified with the LCDM cosmology"),
    "M10": ("lax", "bool and NaN accepted by checked_input"),
    "M11": ("marginal", "MARGINAL_OSC given survival credit"),
    "M12": ("nonstrict", "kill comparisons non-strict: a sum or lightest mass equal to a kill edge is killed"),
    "M15": ("v21", "v2.1 contact rule restored in full: an exact survival edge survives, and an exact lightest kill edge "
                   "is not UNRESOLVED_CONTACT"),
    "M16": ("binary64", "binary64 number inputs accepted as their binary64 values instead of rejected"),
    "M17": ("corner_joint", "an unequal-bounds joint read from its four raw corners, each with the box rule removed, "
                            "invalid corners skipped, no hull check"),
    "M18": ("interval_box", "the fixed-lightest box-range checks removed: the endpoints max(sum_lo, 3 x lightest) and sum_hi "
                            "read with the box step off, the sum-only path kept"),
    "M19": ("point_box", "the point rule with the lightest-mass box check removed for every label call, the floor and "
                         "the guards kept"),
    "M20": ("binary64_box", "box-edge and floor comparisons read in binary64: the sum and the edge as binary64 numbers, with "
                            "the 3x guard, the input checks, the cosmology thresholds and the reported values exact"),
    "M21": ("point_raise", "point rule 2 raises ValueError instead of FAIL_OSC: the sum-only rejection "
                           "below floor_box3 and the fixed-mass box rejection, in label step 2; the interval and joint branches, the point guard "
                           "and the central-floor disposition kept"),
    "M22": ("joint_hull", "both hull exits of classify_joint removed: the sum_hi and sum_lo box checks never return FAIL_OSC, "
                          "so an unequal-bounds joint returns UNRESOLVED_INTERVAL after the input checks, the 3x guard and the "
                          "equal-bound delegation, which are kept"),
    "M23": ("straddle_inbox", "a straddling interval takes the label of its one in-box endpoint, unclipped; a straddle with no "
                              "in-box endpoint stays UNRESOLVED_INTERVAL"),
    "M24": ("io_corners", "IO box corners exchanged: S_min takes the upper corner's radicands and S_max the lower corner's, for IO "
                          "edges only; each edge keeps its corner name"),
    "M25": ("sum_literal", "the four sum-only floors compared as their v2.3 binary64 literals, as exact decimals: floor_sign and "
                           "floor_enclosure read the literal for a sum-only floor; the fixed-mass edges and the T22 truncation are unchanged"),
    "M26": ("decimal_3x", "every 3x threshold, 3 x lightest, is the gate's historical Decimal product at context precision 28, "
                          "rounded half-even, rather than the exact Fraction; the strict comparisons and the other guard operands "
                          "are unchanged; the Matrix at b25dba1a uses Fraction, so M26 is the historical behaviour"),
    "M27": ("sum_straddle", "a sum-only straddle of either sum-only floor (S_min(0) or the central floor), sum_lo < floor <= sum_hi "
                            "by Rule E, returns UNRESOLVED_INTERVAL_STRADDLE, a label the gate names as a defect; fixed-mass straddles "
                            "and step (iii) disagreements keep UNRESOLVED_INTERVAL"),
    "M28": ("nonstrict_3x", "the 3x guard is non-strict: a sum equal to 3 x lightest raises, at the point, fixed-lightest interval "
                            "and joint guards (sum_hi, and lightest_lo for the joint), with the exact product unchanged; the equality "
                            "cases are B26, I33, I35 and I42, and a sum strictly above 3 x lightest keeps its label"),
    "M29": ("sum_lo_3x", "the fixed-lightest interval guard and the joint guard read sum_lo, not sum_hi, in their 3x comparison, "
                        "still strict, with the exact product, the joint's lower-lightest operand and the point guard unchanged; "
                        "the six candidates of the gate's M29 list are I19, I33, I35, I36, I37 and I42"),
    "M31": ("step3_boundary", "step (iii) of classify_interval returns UNRESOLVED_BOUNDARY_OR_STRADDLE, not UNRESOLVED_INTERVAL, where "
                              "the point dispositions at sum_lo and sum_hi differ (both returns of that clause); agreeing endpoints, "
                              "steps (i) and (ii) and the joint rule are unchanged"),
    "M32": ("malformed_unresolved", "the malformed bound checks return UNRESOLVED_INTERVAL, not ValueError: reversed sum bounds in "
                                    "either route, and a missing or reversed lightest bound in the joint route; scalar validation, the "
                                    "point rule, the 3x guards and the well-formed paths are unchanged"),
    "M34": ("joint_guard_hi", "the joint 3x guard reads lightest_hi instead of lightest_lo for the default guard bound (the operand "
                             "only: the diagnostic text, the M34 control and the rest of classify_joint are unchanged)"),
    "M35": ("f60_decision", "the decision floors at lightest mass 0 (the min and best corners, read by box_sign for a Fraction sum) "
                            "are the 60-decimal F60 strings used as exact constants, not Rule E; floor_sign, the enclosures, T21, "
                            "T22, the reporting and the handoff are unchanged"),
    "M36": ("blanket_survival", "the in-box survival branches of label, UNRESOLVED_CONTACT and UNRESOLVED_CONVENTION, return "
                                "SURVIVES_OSC_LCDM for every caller of label (the guards, the floor and box checks, the DE return and "
                                "the strict kill are unchanged)"),
    "M37": ("upper_edge_untested", "the fixed-mass box step of label does not reject a sum strictly above the upper box edge, so "
                                   "such a sum is not FAIL_OSC, for every caller of label (the lower edge, the open-edge control, "
                                   "the sum-only floor, the input and 3x guards and the later steps are unchanged)"),
    "M40": ("outside_unresolved", "the two wholly-outside exits of classify_interval and the two hull exits of classify_joint "
                                  "return UNRESOLVED_INTERVAL instead of FAIL_OSC, for every caller of those functions (the "
                                  "comparisons, the input and 3x guards, the equal-bounds delegation, the straddle and endpoint "
                                  "logic and M22's switch are unchanged)"),
    "M41": ("raw_boundary_straddle", "the step (ii) straddle return of classify_interval, for an interval at a fixed lightest mass "
                                    "with a box edge inside it, returns UNRESOLVED_BOUNDARY_OR_STRADDLE instead of UNRESOLVED_INTERVAL "
                                    "(the sum-only straddles, the other returns, and every point, joint, row and subregion-probe label "
                                    "are unchanged)"),
    "M14": ("flag_nonstrict", "the 0.126 and 0.177 eV flags use >= in place of > (the gate's M14: flag changes R24, R26) for both the per-row and the boundary evaluations of check_T14 (T14 only; every other flag and the ordinary strict rule are unchanged)"),
}
# The check the gate names as the one that kills each mutant (alone).
KILLED_BY = {"M43": ["T34"], "M44": ["T34"], "M45": ["T34"], "M46": ["T33"], "M47": ["T33"], "M48": ["T33"],
             "M30": ["T22"],
             "M38": ["T32"], "M39": ["T32"], "M42": ["T32"],
             "M13": ["T17"], "M33": ["T24"],
             "M1": ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"],
             "M2": ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"],
             "M3": ["points", "rows"],
             "M4": ["T17", "T22", "T24", "T31_partition", "T32", "T33", "points", "rows"],
             "M5": ["T22", "T24", "T31_handoff", "T32", "T34", "points", "rule_b"],
             "M6": ["T22", "T24", "T32", "T34", "points", "rows"],
             "M7": ["T14"],
             "M8": ["T17", "T24", "T28", "T31_partition", "points", "rows"],
             "M9": ["points", "rows"],
             "M10": ["T6"],
             "M11": ["T24", "T32", "points", "rows"],
             "M12": ["points", "rows"],
             "M15": ["T24", "T31_partition", "points", "rows"],
             "M16": ["T16", "T6"],
             # M17 (D98): the live set under the mutant, measured (calcite #8116); not a gate name. T23 joins at D101 (I37).
             "M17": ["T17", "T23", "T28"],
             # M18 (D100): the live set under the mutant, measured (calcite #8375); not a gate name. T23 joins at D101 (I33, I35 and I36).
             "M18": ["T17", "T23", "T24", "T28"],
             # M19 (D99): the live set under the mutant, measured (calcite #8263); not a gate name. T23 joins at D101 (B26).
             "M19": ["T23", "T24", "T31_partition", "T32", "T33", "points"],
             # M20 (D106): the live set under the mutant, measured (calcite #8947 and #9062); not a gate name. Its thirteen
             # point flips are calcite's list in #9062; its interval flips are read by T24 only where they straddle.
             "M20": ["T24", "T31_partition", "T32", "T33", "points"],
             # M21 (D107): measured under the mutant (#9098 asked for the full set after D106); T23, T24 and T31_partition read the moved points.
             "M21": ["T23", "T24", "T31_partition", "T32", "T33", "points", "rows"],
             # M22 (D108): measured under the mutant (calcite #9789 on e31f9cee); not a gate name. Its four joint flips are I06, I08, I37 and I42.
             "M22": ["T17", "T23", "T28"],
             # M23 (D109): measured under the mutant (calcite #9921, the gate-order ruling of #9789); not a gate name. Its straddle
             # flips are I05, I11, I12, I14, I19, I21 and I27; the gate's M23 line names I05, I11, I12 and I14 as changed at freeze, and
             # the kill set follows the measured flips.
             "M23": ["T17", "T24"],
             # M24 (D110): measured under the mutant (calcite #10039, gate order); not a gate name. Its 18 label flips are the nine
             # freeze fixtures (B06, B13, I10, I11, R16, R17, R19, R22, R29) and B22, B23, B24, B30, I27, I28, I29, I30 and I31. The
             # measured kill set reads T17, T22, T24, T31_handoff, T32, T33, T34, points, rows and rule_b. T21 also fails and is outside
             # KILL_CHECKS, as under M5 and M6; I28, I29 and I31 are read by no check (the D77 gap).
             "M24": ["T17", "T22", "T24", "T31_handoff", "T32", "T33", "T34", "points", "rows", "rule_b"],
             # M25 (D111): measured under the mutant (calcite #10129, gate order); not a gate name. Its 13 label flips are the twelve
             # freeze fixtures (B18, B19, B22, B24, I21, I22, I23, I24, I27, I28, I30, I31) and B28. The measured kill set reads
             # T24 (I21, I24, I27, I30), T32 (the four floors' 60-place values), T34 (the crossings and the IO footprint) and points
             # (B18, B19, B22, B24, B28). T21 also fails and is outside KILL_CHECKS, as under M5, M6 and M24; T22 is unchanged.
             "M25": ["T24", "T32", "T34", "points"],
             # M26 (D112): measured under the mutant (calcite #10253, gate order); not a gate name. Its 7 label flips are the six freeze
             # fixtures (B25, B26, I32, I33, I34, I35) and I42. The gate's M26 prose line names the six; its structured changed_at_freeze_v2_6
             # to v2_8 lists name I42 as well (D113 corrects the D112 wording, which said the gate does not name it). I42's sum_hi equals
             # 3 x lightest_lo exactly, an equality control like B26, I33 and I35. The measured kill set reads T23 (the six freeze
             # fixtures), T28 (I34, I35, I42, and the M34 control's line for I34) and points (B25, B26). T21, T24 and T34 measure nothing new.
             "M26": ["T23", "T28", "points"],
             # M27 (D113): measured under the mutant (calcite #10410, gate order). Its five label flips are the gate's frozen list, I14,
             # I21, I24, I27 and I30. I14, I21 and I27 straddle the box floor S_min(0); I24 and I30 straddle the central floors only,
             # which the gate's sources and T34 name as step (ii) floors, so the check reads both sum-only floors (a scope call for calcite).
             # The measured kill set reads T17 (I14) and T24 (the five straddles). T21, T34 and the rest measure nothing new.
             "M27": ["T17", "T24"],
             # M28 (D114): measured under the mutant (calcite #10603, gate order); not a gate name. Its four label flips are the gate's
             # freeze fixtures B26, I33, I35 and I42, each FAIL_OSC to RAISE_ValueError. The measured kill set reads T23 (B26, I33, I35),
             # T28 (I35 and I42, and the M34 control's line, which goes empty), points (B26) and T31_partition (I19's first breakpoint,
             # the rational 0.0675, which is exactly 3 x lightest and is not a fixture endpoint). T21, T24 and T34 measure nothing new.
             "M28": ["T23", "T28", "T31_partition", "points"],
             # M29 (D115): measured under the mutant (calcite #10781, gate order); not a gate name. Its six label flips are the gate's M29
             # list, I19, I33, I35, I36, I37 and I42: I19 from UNRESOLVED_INTERVAL, the other five from FAIL_OSC, each to RAISE_ValueError.
             # The measured kill set reads T23 (I33, I35, I36 and I37, and the no-raise window of I36 and I37), T24 (I19's straddle, which
             # the gate expects to stay UNRESOLVED_INTERVAL) and T28 (I35, I37 and I42, and the M34 control's line, which gains I06).
             # T21, T34 and T31_partition measure nothing new. The T34_gap_claim line is the baseline's own and is not a kill.
             "M29": ["T23", "T24", "T28"],
             # M31 (D116): measured under the mutant (calcite #10889, gate order); not a gate name. Its five label flips are the gate's
             # frozen M31 list, I02, I13 and I41, and I24 and I30, which straddle the central floor and reach step (iii) on the base path
             # (endpoints MARGINAL_OSC and SURVIVES_OSC_LCDM). The measured kill set reads T17 (I02 and I13) and T24 (I24 and I30). I41
             # flips, but no check reads its label (the D77 and D82 open list), so it is not a kill. T21, T34 and T31_partition measure nothing new.
             "M31": ["T17", "T24"],
             # M32 (D117): measured under the mutant (calcite #11026, gate order); not a gate name. Its three label flips are I38 (a
             # single-mass interval with sum_lo above sum_hi, which raises in both routes), I39 (a joint with lightest_lo above
             # lightest_hi) and I40 (a joint with lightest_hi missing), each from RAISE_ValueError to UNRESOLVED_INTERVAL. The measured
             # kill set reads T6 (the battery row sum_lo above sum_hi, which no longer raises) and T28 (I38, I39 and I40). I18 and B16
             # keep their 3x raises.
             "M32": ["T28", "T6"],
             # M34 (D118): measured under the mutant (calcite #11196, gate order, operand only); not a gate name. Its one label flip is
             # I42 (a joint with sum_hi equal to 3 x lightest_lo and a larger lightest_hi), FAIL_OSC to RAISE_ValueError, with the
             # unchanged text "3x guard on lightest_lo" as its reason. The measured kill set is T28 alone: its I42 line, and its
             # changed-set line, which reads [] because the default and the explicit hi reading now agree.
             "M34": ["T28"],
             # M35 (D119): measured under the mutant (calcite #11434, option (a)); not a gate name. Its four label flips are B27 and
             # B29, FAIL_OSC to MARGINAL_OSC, and B28 and B30, MARGINAL_OSC to SURVIVES_OSC_LCDM, the four sum-only floors' F60 sums.
             # The measured kill set is points alone. No check record moves. T34_gap_claim fails at the baseline too, so it is not a kill.
             "M35": ["points"],
             # M36 (D120): measured under the mutant (calcite #11605: M36 alone on D119, the global label() switch); not a gate name.
             # Its 18 fixture flips are the gate's changed-at-freeze list: B03, B11, B13, I02, I13, I17, I41, I43.p5 to I43.p8, R06, R07,
             # R08, R12, R18, R19 and R20. The measured kill set is T17, T24, T31_partition, T32, T33, points and rows: T32 and T33 each see
             # an NO S_max edge flip, at 0.0225 and 0.022 eV. The changed record blocks are edges, intervals, subregions and partition.
             # T34_gap_claim fails at the baseline too, so it is not a kill.
             "M36": ["T17", "T24", "T31_partition", "T32", "T33", "points", "rows"],
             # M37 (D121): measured under the mutant (calcite #11710: M37 alone on D120, the global label() switch); not a gate name.
             # Its six fixture flips are the gate's changed-at-freeze list: B04, B08, B10 and B14 (B10 to KILLED_OSC_95, B14 to
             # UNRESOLVED_DE, B04 and B08 to UNRESOLVED_CONVENTION), and I43.p9 and I43.p10. T32 and T33 each see an S_max outside
             # neighbour flip, at NO 0.0225, NO 0.022 and IO 0.0225 eV, which the gate's T32 and T33 lists do not name; they are measured
             # effects, and the gate stays frozen. The changed record blocks are edges, partition and subregions. T34_gap_claim fails at
             # the baseline too, so it is not a kill.
             "M37": ["T24", "T31_partition", "T32", "T33", "points"],
             # M40 (D122): measured under the mutant (calcite #11830 approves option B on D121 f0938655: M40 alone, a run-local switch at
             # both wholly-outside exits of classify_interval and both hull exits of classify_joint); not a gate name. Its twelve fixture
             # flips are the gate's changed-at-freeze list: I01, I04, I15, I20, I26, I33, I35 and I36 (I35 through the equal-bounds
             # delegation), and I06, I08, I37 and I42 (joints), each FAIL_OSC to UNRESOLVED_INTERVAL and nothing else moved. On the four
             # unequal-bound joints it is M22's effect exactly. The kill set is T17 (5), T23 (4) and T28 (5). The changed record blocks
             # are intervals, joints and t23. T34_gap_claim fails at the baseline too, so it is not a kill.
             "M40": ["T17", "T23", "T28"],
             # M41 (D123): measured under the mutant (calcite #11894 approves option A on D122 07708fa5: M41 alone, a run-local switch at
             # the step (ii) straddle return of classify_interval, labelled only at a fixed lightest mass); not a gate name. Its five
             # fixture flips are the gate's changed-at-freeze list: I05, I11, I12, I19 and I43, each UNRESOLVED_INTERVAL to
             # UNRESOLVED_BOUNDARY_OR_STRADDLE, and nothing else in the points, joints, rows or subregion probes moved. The kill set is
             # T17 (3) and T24 (5). The changed record blocks are intervals (I05, I11 and I12) and subregions (the straddles I05, I11, I12, I19
             # and I43). T34_gap_claim fails at the baseline too, so it
             # is not a kill.
             "M41": ["T17", "T24"],
             # M14 (D124): measured under the mutant (calcite #12306: option A on D123 5689ee78, M14 alone, a run-local switch that
             # strict_flags reads for the two named flags R24 and R26). T14 fails four times: the per-row flags of R24 and R26, and the
             # boundary records of R24 and R26 at 0.126 and 0.177 eV. The baseline T14 is clean, the control still names R24 and R26,
             # and no other check moves.
             "M14": ["T14"]}
# The checks whose failure counts as a kill. T34_gap_claim reports a printed bound and is not a kill. T14 joined at D87
# with M7; no registered mutant before M7 moves a flag, so no kill set before D87 changes. T6 joined at D91 with M10:
# no mutant before M10 changes a guard, so no kill set before D91 changes. T16 joined at D95 with M16: no mutant before M16
# changes a numerics input, so no kill set before D95 changes. T23 joined at D101 with the guard on the eight
# fixtures B25, B26 and I32 to I37: M17, M18 and M19 move some of them and no other mutant does, so only their
# kill sets change. T31_partition (D102) joins at D104 on calcite's ruling (#8709): it kills M1, M2, M4, M8, M15 and M19, the
# six mutants it measures, and no other set changes. T31_handoff (D103) joins at D105 on calcite's ruling (#8813): it kills M5
# alone at D105, the one mutant it measured then (M24 also fails it from D110, see below), and no other set changes. M20 (D106) adds no check: the roster is unchanged, and the
# binary64 switch is off outside an M20 run, so no other kill set changes. M21 (D107) adds no check either: the roster is
# unchanged, and the point rule 2 switch is off outside an M21 run. M22 (D108) adds no check either: T17, T23 and T28 already read
# the joints it moves, and the hull switch is off outside an M22 run. M23 (D109) adds no check either: T17 and T24 already read
# the straddles it moves, and the straddle switch is off outside an M23 run. M24 (D110) adds no check either: its measured kill
# set reads checks that KILL_CHECKS already holds, and the IO corner switch is off outside an M24 run. M25 (D111) adds no check
# either: T24, T32, T34 and points already read the floors and the points it moves, and the literal switch is off outside an
# M25 run. M26 (D112) adds no check either: T23, T28 and points already read the six guard fixtures and I42 that it moves, and the
# decimal switch is off outside an M26 run. M27 (D113) adds no check either: T17 and T24 already read the straddles it moves, and
# the straddle label switch is off outside an M27 run. M28 (D114) adds no check either: T23, T28, T31_partition and points already read
# the four equality fixtures and I19's first breakpoint that it moves, and the non-strict switch is off outside an M28 run.
# M29 (D115) adds no check either: T23, T24 and T28 already read the six window fixtures, I19's straddle and the M34 control that it
# moves, and the sum-lo switch is off outside an M29 run.
# M31 (D116) adds no check either: T17 and T24 already read the intervals and straddles that it moves (I02, I13, I24 and I30). I41 moves
# too, and no check reads it (the D77 and D82 gap). The step (iii) switch is off outside an M31 run.
# M32 (D117) adds no check either: T6 and T28 already read the battery row and the three malformed fixtures that it moves, and the
# malformed switch is off outside an M32 run.
# M34 (D118) adds no check either: T28 already reads I42 and the M34 control, and the joint guard switch is off outside an M34 run.
# M35 (D119) adds no check either: points already reads B27 to B30, the four sum-only fixtures that it moves, and the F60 switch is off
# outside an M35 run.
# M36 (D120) adds no check either: its kills are read by checks that KILL_CHECKS already holds (T17, T24, T31_partition, T32, T33,
# points and rows), and the blanket survival switch is off outside an M36 run. I41 moves too, and no runner check reads it; the suite
# captures its flip by a direct outcome assertion (calcite #11605).
# M37 (D121) adds no check either: its kills are read by checks that KILL_CHECKS already holds (T24, T31_partition, T32, T33 and
# points), and the upper-edge switch is off outside an M37 run (calcite #11710).
# M40 (D122) adds no check either: its kills are read by checks that KILL_CHECKS already holds (T17, T23 and T28), and the
# outside-exit switch is off outside an M40 run (calcite #11830).
# M41 (D123) adds no check either: its kills are read by checks that KILL_CHECKS already holds (T17 and T24), and the straddle label
# switch is off outside an M41 run (calcite #11894).
# M14 (D124) adds no check either: its kill is read by T14, which KILL_CHECKS already holds, and the flag switch is off outside
# an M14 run (calcite #12306).
KILL_CHECKS =("constants", "rule_b", "T6", "T16", "T31", "T31_partition", "T31_handoff", "T32", "T33", "points", "rows",
               "T34", "T28", "T17", "T24", "T22", "T14", "T23")
# The ten T24 intervals that T34's text names as the step (ii) crossings of the footprint.
EXPECTED_CROSSINGS = ("I05", "I11", "I12", "I14", "I19", "I21", "I24", "I27", "I30", "I43")


# ---------------------------------------------------------------- strict reading of the gates

def _no_constant(token):
    raise ValueError("non-finite constant in gate: " + token)


def _no_duplicates(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate key in gate: " + key)
        out[key] = value
    return out


def parse_strict(text):
    """Parse gate text: ASCII only, no non-finite constants, no duplicate keys, numbers as Decimal."""
    text.encode("ascii")
    return json.loads(text, parse_constant=_no_constant, parse_float=Decimal, object_pairs_hook=_no_duplicates)


def strict_load(path, pin):
    raw = pathlib.Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("sha256 pin mismatch for " + pathlib.Path(path).name)
    return parse_strict(raw.decode("ascii"))


def dec_fraction(text):
    """Exact value of a number from the gate: a plain decimal or fraction string, or a JSON number
    that parse_strict has already read as a Decimal (its spelling is exact in Fraction). Any other type,
    including a binary64 number or a bool, raises TypeError."""
    if not isinstance(text, (Decimal, str)):
        raise TypeError("expected a Decimal or a string, not %s" % type(text).__name__)
    if isinstance(text, Decimal):
        if not text.is_finite():
            raise ValueError("non-finite number in gate")
        return Fraction(text)
    if not PLAIN_NUMBER.match(text):
        raise ValueError("not a plain decimal or fraction string: %r" % (text,))
    return Fraction(text)


def checked_input(name, value):
    """Gate rules.evaluation_order, step 1, for one sum or lightest mass: a Fraction, a Decimal or a decimal
    string, returned as an exact Fraction. Any other type (a binary64 number, a bool, None) raises TypeError; under the M16
    switch (D95) a finite binary64 number is returned as its binary64 value instead.
    A NaN, an infinity, a negative value, and a string that is not digits with an optional fraction part
    (such as 1/3 or 1e-2) raise ValueError."""
    if _LAX_GUARDS.get():   # M10 (D91): a bool counts as 1 or 0, and a NaN as 0, so the guard lets them through
        if isinstance(value, bool):
            return Fraction(int(value))
        if isinstance(value, Decimal) and value.is_nan():
            return ZERO
    if _BINARY64_INPUTS.get() and isinstance(value, BINARY64_TYPE) and math.isfinite(value):
        value = Fraction(value)   # M16 (D95): a finite binary64 number is accepted as its binary64 value, not rejected
    if isinstance(value, Fraction):
        q = value
    elif isinstance(value, Decimal):
        if not value.is_finite():
            raise ValueError("%s is not finite" % name)
        q = Fraction(value)
    elif isinstance(value, str):
        if not DECIMAL_STRING.match(value):
            raise ValueError("%s is not a decimal string: %r" % (name, value))
        q = Fraction(value)
    else:
        raise TypeError("%s must be a Decimal or a decimal string, not %s" % (name, type(value).__name__))
    if q < 0:
        raise ValueError("%s is negative" % name)
    return q


def one_of(name, value, allowed):
    """An ordering, a cosmology or a guard bound must be one of the named strings (gate step 1). Anything else
    raises ValueError, so an unknown guard bound can never be read as the lightest_hi control."""
    if value not in allowed:
        raise ValueError("%s must be one of %s, not %r" % (name, ", ".join(allowed), value))
    return value


def exact_decimal(q):
    """Exact decimal spelling of a non-negative Fraction whose denominator divides a power of ten."""
    if q < 0:
        raise ValueError("negative value")
    k = 0
    while (q * 10 ** k).denominator != 1:
        k += 1
        if k > 400:
            raise ValueError("not a terminating decimal")
    digits = str(int(q * 10 ** k)).rjust(k + 1, "0")
    return digits if k == 0 else digits[:-k] + "." + digits[-k:]


def fixed_decimal(q, places):
    """Decimal spelling of a non-negative Fraction rounded to a fixed number of places."""
    n = math.floor(q * 10 ** places + Fraction(1, 2))
    digits = str(n).rjust(places + 1, "0")
    return digits[:-places] + "." + digits[-places:]


def is_square(q):
    """True when the non-negative rational q is the square of a rational."""
    p, r = q.numerator, q.denominator
    return math.isqrt(p) ** 2 == p and math.isqrt(r) ** 2 == r


# ---------------------------------------------------------------- Rule E and certified brackets

def rule_e(s, x, A, B):
    """Exact sign of s - (x + sqrt(A) + sqrt(B)), for rational s, x >= 0 and rational A, B >= 0.

    T = s - x and Q = T^2 - A - B. The sign is -1 when T < 0 or Q < 0; otherwise it is the sign of
    Q^2 - 4AB. This covers the gate's text: Q = 0 gives -1 when AB > 0 and 0 when AB = 0.
    """
    for value in (s, x, A, B):
        if not isinstance(value, Fraction):
            raise TypeError("Rule E takes exact fractions only")
    if x < 0 or A < 0 or B < 0:
        raise ValueError("Rule E needs x, A, B >= 0")
    T = s - x
    if T < 0:
        return -1
    Q = T * T - A - B
    if Q < 0:
        return -1
    D = Q * Q - 4 * A * B
    return (D > 0) - (D < 0)


def _dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


@functools.lru_cache(maxsize=None)
def enclosure(x, A, B):
    """A bracket (lo, hi), 41 places apart, with lo < x + sqrt(A) + sqrt(B) < hi, certified by Rule E."""
    with localcontext() as ctx:
        ctx.prec = 120
        approx = _dec(x) + _dec(A).sqrt() + _dec(B).sqrt()
        units = int(approx.scaleb(PLACES).to_integral_value(rounding=ROUND_FLOOR))
    for k in (0, -1, 1):    # the approximation is far finer than one grid step; neighbours are a margin
        lo = Fraction(units + k, 10 ** PLACES)
        hi = lo + GRID
        if rule_e(lo, x, A, B) < 0 and rule_e(hi, x, A, B) > 0:
            return lo, hi
    raise ArithmeticError("no certified 41-place bracket")


# ---------------------------------------------------------------- edges (Rule B)

@dataclass(frozen=True)
class Edge:
    """A box edge or a sum-only floor: x + sqrt(A) + sqrt(B) with the radicands A, B carrying x^2."""
    name: str
    ordering: str
    corner: str          # "min", "max" or "best"
    lightest: Fraction   # 0 for the sum-only floors
    A: Fraction
    B: Fraction

    def key(self):
        return (self.ordering, self.corner, self.lightest)


def edge_name(ordering, corner, text):
    if text == "0" and corner == "min":
        return "%s box3 floor" % ordering
    return "S_%s(%s, %s)" % (corner, ordering, text)


def box_edge(ordering, corner, lightest, name=""):
    """Rule B: S_min and S_max of the closed 3-sigma box at a lightest mass x >= 0. _IO_CORNER_SWAP (M24, D110) exchanges the
    two IO corners for the M24 run only: S_min takes the upper corner's radicands and S_max the lower corner's. The edge keeps
    its requested corner name, so the records and the reference lookups keep their labels."""
    x2 = lightest * lightest
    used = corner
    if ordering == "IO" and corner in ("min", "max") and _IO_CORNER_SWAP.get():   # M24 (D110): the IO corners exchanged
        used = "max" if corner == "min" else "min"
    if ordering == "NO" and used == "min":
        A, B = x2 + A_LO, x2 + B_LO
    elif ordering == "NO" and used == "max":
        A, B = x2 + A_HI, x2 + B_HI
    elif ordering == "IO" and used == "min":
        A, B = x2 + C_LO, x2 + C_LO - A_HI
    elif ordering == "IO" and used == "max":
        A, B = x2 + C_HI, x2 + C_HI - A_LO
    else:
        raise ValueError("no box corner for %s %s" % (ordering, corner))
    return Edge(name, ordering, corner, lightest, A, B)


def floor_mode():
    """The (IC19, linear) pair of the central floors: the pair that run_checks set for the call in progress in this
    context (D88), or the module pair when no run is in progress, which the direct readers and their tests use."""
    mode = _FLOOR_MODE.get()
    return (CENTRAL_IC19, CENTRAL_LINEAR) if mode is None else mode


def dispatch_ordering(ordering):
    """The ordering whose edges and thresholds classify a fixture: its own, or under M8 (D89) the other one. An ordering
    that is neither NO nor IO is returned unchanged, so step 1 still refuses it."""
    if _ORDERING_SWAP.get() and ordering in OTHER_ORDERING:
        return OTHER_ORDERING[ordering]
    return ordering


def dispatch_cosmology(cosmology):
    """The cosmology whose ceilings classify a fixture: its own, or under M9 (D90) LCDM for a DE fixture. A value that is
    neither LCDM nor DE is returned unchanged, so step 1 still refuses it."""
    if _DE_LCDM.get() and cosmology == "DE":
        return "LCDM"
    return cosmology


def central_edge(ordering):
    """Rule E at lightest mass 0 with the best-fit splittings: the central floor. Under M5 (the IC19 switch, D85)
    the IC19 best fits replace IC24 here; the gate's frozen references still quote IC24, and rule_b and T32 compare
    against them."""
    ic19 = floor_mode()[0]
    if ordering == "NO":
        return Edge("NO central floor", "NO", "best", ZERO, A_BEST, B_IC19_BEST if ic19 else B_BEST)
    c = C_IC19_BEST if ic19 else C_BEST
    return Edge("IO central floor", "IO", "best", ZERO, c, c - A_BEST)


def _grid_below(v, places):
    """The largest multiple of 10^-places strictly below the exact rational v: lo < v <= lo + 10^-places, the convention
    of certified_truncation (D86)."""
    ceiling = -((-v.numerator * 10 ** places) // v.denominator)
    return Fraction(ceiling - 1, 10 ** places)


def linear_floor(e):
    """True when e is a central floor and the M6 switch is on. Its value is then A + B, with no square roots (D86)."""
    return floor_mode()[1] and e.corner == "best"


# D111 (M25): the four v2.3 binary64 literals of the gate's M25 line, keyed by (ordering, corner). "min" is the 3-sigma box floor
# S_min(0) and "best" the central floor, both at lightest mass 0. Each literal is the binary64 value of 0.0 + sqrt(a) + sqrt(b);
# the suite proves that repr(edge_binary64(floor)) equals it and that the gate's M25 line quotes it.
SUM_ONLY_LITERAL = {("NO", "min"): Fraction("0.057826228915180425"), ("NO", "best"): Fraction("0.05878431004734465"),
                    ("IO", "min"): Fraction("0.09758237272825773"), ("IO", "best"): Fraction("0.09892232664659655")}

# D119 (M35): the four 60-decimal F60 strings of the gate's sum-only floors (derived_expected.sum_only_floors_decimal, which the
# *_report_F60 thresholds repeat), keyed by (ordering, corner). "min" is the 3-sigma box floor S_min(0) and "best" the central floor,
# both at lightest mass 0. Each literal is the exact rational of its string; the suite proves that each equals the gate's string.
SUM_ONLY_F60 = {("NO", "min"): Fraction("0.057826228915180421949464519000843842413927598494487623901443"),
                ("NO", "best"): Fraction("0.058784310047344650058868771197323991096078591840596908337058"),
                ("IO", "min"): Fraction("0.097582372728257718947085316630290859366547488333974399237609"),
                ("IO", "best"): Fraction("0.098922326646596544784353714532732867204660430858916457794407")}


def sum_only_literal(e):
    """M25 (D111): the literal that stands for a sum-only floor (lightest mass 0, corner "min" or "best") when run_checks sets
    _SUM_LITERAL for the M25 run only; otherwise None. A fixed-mass edge never qualifies, and floor_truncation (the T22
    rendering, M30's path) does not call this."""
    if not _SUM_LITERAL.get() or e.lightest != 0 or e.corner not in ("min", "best"):
        return None
    return SUM_ONLY_LITERAL[(e.ordering, e.corner)]


def floor_sign(s, e):
    """Exact sign of s - (the value of edge e), for a Fraction s. Under M6 a central floor is A + B (D86); under M25 a
    sum-only floor is its literal (D111)."""
    lit = sum_only_literal(e)
    if lit is not None:
        return (s > lit) - (s < lit)
    if linear_floor(e):
        return (s > e.A + e.B) - (s < e.A + e.B)
    return rule_e(s, e.lightest, e.A, e.B)


def floor_enclosure(e):
    """A bracket (lo, hi), 41 places apart, with lo < value(e) <= hi. Under M25 a sum-only floor is bracketed by its literal
    (D111), which lies on the 41-place grid. Under M6 a central floor is A + B, bracketed on the same grid (D86); every other
    edge is bracketed by enclosure."""
    lit = sum_only_literal(e)
    if lit is not None:
        return lit - GRID, lit
    if linear_floor(e):
        lo = _grid_below(e.A + e.B, PLACES)
        return lo, lo + GRID
    return enclosure(e.lightest, e.A, e.B)


def floor_truncation(e, places):
    """The lower truncation of the value of edge e: certified_truncation, or under M6 the grid value below A + B (D86)."""
    if linear_floor(e):
        return _grid_below(e.A + e.B, places)
    return certified_truncation(e.lightest, e.A, e.B, places)


def sign_diff(a, b):
    """Exact sign of a - b. Each side is a Fraction (a rational sum or threshold) or an Edge."""
    if isinstance(a, Fraction) and isinstance(b, Fraction):
        return (a > b) - (a < b)
    if isinstance(a, Fraction):
        return floor_sign(a, b)
    if isinstance(b, Fraction):
        return -floor_sign(b, a)
    if a.key() == b.key() and (a.A, a.B) == (b.A, b.B):
        return 0
    lo_a, hi_a = floor_enclosure(a)
    lo_b, hi_b = floor_enclosure(b)
    if hi_a <= lo_b:
        return -1
    if lo_a >= hi_b:
        return 1
    raise ArithmeticError("two edges are not separated at %d places" % PLACES)


# ---------------------------------------------------------------- M20 (D106): box and floor comparisons in binary64

def to_binary64(q):
    """The binary64 number nearest the exact rational q >= 0 (Python's integer true division rounds correctly)."""
    return q.numerator / q.denominator


def edge_binary64(e):
    """The value of edge e in binary64 arithmetic: its lightest mass and radicands rounded to binary64, then
    x + sqrt(A) + sqrt(B) with each operation rounded. Under M6 (linear_floor) a central floor is A + B."""
    if linear_floor(e):
        return to_binary64(e.A) + to_binary64(e.B)
    return to_binary64(e.lightest) + math.sqrt(to_binary64(e.A)) + math.sqrt(to_binary64(e.B))


def f60_decision_floor(s, e):
    """M35 (D119): the pinned F60 rational that stands for a decision floor at lightest mass 0 (corner "min" or "best") when
    run_checks sets _F60_DECISION for the M35 run only, for a Fraction sum s; otherwise None. An Edge s keeps Rule E, and so
    does every reader outside box_sign."""
    if not _F60_DECISION.get() or not isinstance(s, Fraction) or e.lightest != 0 or e.corner not in ("min", "best"):
        return None
    return SUM_ONLY_F60[(e.ordering, e.corner)]


def box_sign(s, e):
    """Sign of s - e for a box edge or a floor (the classifier's comparisons). Under M35 (D119) a Fraction sum against a
    lightest-mass-0 min or best floor is compared with its F60 constant (f60_decision_floor). Under M20 (D106) the sum, given as a
    Fraction or an Edge, and the edge e are read in binary64 and compared there; otherwise this is the exact sign_diff."""
    f60 = f60_decision_floor(s, e)
    if f60 is not None:
        return (s > f60) - (s < f60)
    if not _BINARY64_COMPARE.get():
        return sign_diff(s, e)
    a = edge_binary64(s) if isinstance(s, Edge) else to_binary64(s)
    b = edge_binary64(e) if isinstance(e, Edge) else to_binary64(e)
    return (a > b) - (a < b)


# ---------------------------------------------------------------- evaluation rules 1 to 8

def thresholds(gate):
    out = {}
    for ordering in ("NO", "IO"):
        t = gate["thresholds"][ordering]
        out[ordering] = {"survival": dec_fraction(t["survival_edge"]),
                         "kill_sum": dec_fraction(t["kill_sum"]),
                         "kill_lightest": dec_fraction(t["kill_lightest"])}
    return out


class PointRule2Raise(ValueError):
    """The M21 (D107) exception: point rule 2 raising where the gate says FAIL_OSC. It is a ValueError, so the callers that
    already read a ValueError from label as RAISE still do; check_edges catches this class alone (calcite #9468)."""


def _rule2_box_reject(reason):
    """Point rule 2's rejection of a sum outside the closed box (D33): FAIL_OSC. Under M21 (D107) it raises PointRule2Raise,
    the exception the mutant names, for the M21 run only (_POINT_RULE2_RAISE)."""
    if _POINT_RULE2_RAISE.get():
        raise PointRule2Raise("M21 point rule 2 raises: " + reason)
    return "FAIL_OSC"


def three_x(lightest):
    """3 x lightest mass: the threshold of each 3x guard and of the interval endpoint max(sum_lo, 3 x lightest). Exact (a
    Fraction) unless the M26 switch is on (D112); then it is the gate's historical Decimal product, 3 times the exact decimal of
    lightest at context precision 28 rounded half-even, read back as a Fraction."""
    if not _DECIMAL_3X.get():
        return 3 * lightest
    with localcontext() as ctx:
        ctx.prec = 28
        ctx.rounding = ROUND_HALF_EVEN
        return Fraction(3 * Decimal(exact_decimal(Fraction(lightest))))


def three_x_rejects(s, lightest):
    """The rejecting comparison of every 3x guard (D37): a sum below 3 x lightest raises, and equality passes. Under M28 (D114)
    equality raises too, for the M28 run only (_NONSTRICT_3X). s is a Fraction or an Edge; sign_diff is exact for both, so the
    base comparison is unchanged."""
    sign = sign_diff(s, three_x(lightest))
    return sign < 0 or (sign == 0 and _NONSTRICT_3X.get())


def blanket_survival(verdict):
    """M36 (D120): the survival verdict in place of an in-box UNRESOLVED_CONTACT or UNRESOLVED_CONVENTION (the two verdicts that
    label passes here), when run_checks sets _BLANKET_SURVIVAL for the M36 run only; otherwise the verdict unchanged."""
    return "SURVIVES_OSC_LCDM" if _BLANKET_SURVIVAL.get() else verdict


def above_upper_edge(c_hi):
    """M37 (D121): the rejection of a sum strictly above the upper box edge in label's fixed-mass box step (c_hi > 0, which
    returns FAIL_OSC through _rule2_box_reject). It is skipped when run_checks sets _UPPER_EDGE_UNTESTED for the M37 run only;
    otherwise c_hi > 0 is returned unchanged."""
    return c_hi > 0 and not _UPPER_EDGE_UNTESTED.get()


def label(s, ordering, lightest, th, cosmology="LCDM", closed=True, contact="gate", central_closed=False, box=True):
    """Gate rules.evaluation_order, steps 1 to 8, for one sum.

    s is a Fraction, a Decimal or a decimal string (a point), or an Edge (a box edge or floor, already exact).
    lightest is the same kinds of value, or None for a sum-only point. closed=False is the open-edge mutant: a sum
    equal to a box edge is FAIL_OSC. contact="v21" is M15 (D75): the v2.1 contact rule, with no contact branch, so an
    exact survival edge survives and an exact lightest kill edge is not UNRESOLVED_CONTACT. Step 1 runs first and raises
    before any label (one_of, checked_input). The 3x guard raises ValueError (equality passes; _NONSTRICT_3X, M28 (D114), makes equality raise too, for the M28 run only).
    central_closed=True is M42 (D79): a sum equal to a
    central floor is MARGINAL_OSC. _MARGINAL_CREDIT (M11, D92) replaces that verdict by the survival verdict of the
    cosmology, for the M11 run only. _NONSTRICT_KILL (M12, D93) makes the two kill comparisons non-strict, for the M12
    run only. _V21_CONTACT (M15, D94) makes contact v21 for the M15 run only. box=False (M17, D98) skips the lightest-mass box step for that call only:
    corner_consensus reads the four raw corners of a joint this way, under _CORNER_CONSENSUS. The 3x guard and the
    sum-only floor are unchanged. _POINT_BOXFREE (M19, D99) skips the lightest-mass box step for every call in the M19 run,
    including the boundary-reference callers and the interval endpoints (classify_interval already applies the same box
    edges, so the interval verdicts do not move); the input guards, the 3x guard and the sum-only floor are unchanged.
    _BINARY64_COMPARE (M20, D106) reads the box-edge and central-floor comparisons of this call in binary64 (box_sign), for
    the M20 run only; the 3x guard, the input guards and the kill and survival thresholds stay exact.
    _POINT_RULE2_RAISE (M21, D107) makes the rule 2 box rejection raise for the M21 run only. The interval and joint callers
    never reach it, because they call label only on sums inside the box.
    _BLANKET_SURVIVAL (M36, D120) returns SURVIVES_OSC_LCDM in place of UNRESOLVED_CONTACT and UNRESOLVED_CONVENTION, for the M36
    run only, for every caller of label (blanket_survival).
    _UPPER_EDGE_UNTESTED (M37, D121) skips the strictly-above-S_max rejection of the fixed-mass box step (above_upper_edge), for
    the M37 run only, for every caller of label; the lower edge, the open-edge control, the sum-only floor, the input and 3x guards,
    and the later steps are unchanged.
    """
    one_of("ordering", ordering, ORDERINGS)
    one_of("cosmology", cosmology, COSMOLOGIES)
    one_of("contact", contact, CONTACTS)
    if _V21_CONTACT.get():   # M15 (D94): the v2.1 contact rule, with no contact branch, for every reader of label
        contact = "v21"
    if _POINT_BOXFREE.get():   # M19 (D99): the lightest-mass box step is off for every call of label in the M19 run
        box = False
    if not isinstance(s, Edge):
        s = checked_input("sum", s)
    if lightest is not None:
        lightest = checked_input("lightest", lightest)
    if lightest is not None and three_x_rejects(s, lightest):
        raise ValueError("3x guard: sum below 3 x lightest")
    if lightest is None:
        c = box_sign(s, box_edge(ordering, "min", ZERO))          # floor_box3 = S_min(0)
        if c < 0:
            return _rule2_box_reject("sum below floor_box3")
        if c == 0 and not closed:
            return "FAIL_OSC"
    elif box:   # box=False (M17, D98) skips this step for that call only
        c_lo = box_sign(s, box_edge(ordering, "min", lightest))
        c_hi = box_sign(s, box_edge(ordering, "max", lightest))
        if c_lo < 0 or above_upper_edge(c_hi):
            return _rule2_box_reject("sum outside the fixed-mass box")
        if (c_lo == 0 or c_hi == 0) and not closed:
            return "FAIL_OSC"
    c_central = box_sign(s, central_edge(ordering))
    if c_central < 0 or (c_central == 0 and central_closed):
        if _MARGINAL_CREDIT.get():   # M11 (D92): the survival verdict of the cosmology replaces MARGINAL_OSC
            return "UNRESOLVED_DE" if cosmology == "DE" else "SURVIVES_OSC_LCDM"
        return "MARGINAL_OSC"
    if cosmology == "DE":
        return "UNRESOLVED_DE"
    t = th[ordering]
    # M3 (D83): the lightest-mass kill and the lightest-mass contact predicates. The flags are absent on the gate, so
    # both read as True; the M3 control sets them to False.
    # M12 (D93): under the non-strict switch a sum equal to the kill sum, and a lightest mass equal to the kill lightest,
    # are killed. run_checks sets _NONSTRICT_KILL for the M12 run only.
    if _NONSTRICT_KILL.get():
        sum_killed = sign_diff(s, t["kill_sum"]) >= 0
        lightest_killed = lightest is not None and lightest >= t["kill_lightest"]
    else:
        sum_killed = sign_diff(s, t["kill_sum"]) > 0
        lightest_killed = lightest is not None and lightest > t["kill_lightest"]
    kill_by_lightest = t.get("lightest_kill", True) and lightest_killed
    contact_by_lightest = t.get("lightest_contact", True) and lightest is not None and lightest == t["kill_lightest"]
    if sum_killed or kill_by_lightest:
        return "KILLED_OSC_95"
    if contact == "gate":
        if sign_diff(s, t["survival"]) == 0 or contact_by_lightest:
            return blanket_survival("UNRESOLVED_CONTACT")
    if sign_diff(s, t["survival"]) > 0:
        return blanket_survival("UNRESOLVED_CONVENTION")
    return "SURVIVES_OSC_LCDM"


# ---------------------------------------------------------------- the reference list

def lightest_of(record):
    value = record.get("lightest_eV")
    return ZERO if value is None else dec_fraction(value)


def edge_from_ref(ref):
    """The Rule B edge a boundary reference names (its id is the edge name)."""
    if ref["corner"] == "best":
        return central_edge(ref["ordering"])
    return box_edge(ref["ordering"], ref["corner"], dec_fraction(ref["lightest_eV"]), ref["id"])


def _named(expr):
    terms = expr.split(" - ")
    value = CONSTANTS[terms[0]]
    for term in terms[1:]:
        value -= CONSTANTS[term]
    return value


def check_constants_in_gate(gate):
    fails = []
    for text in BOX_TEXT:
        if text not in gate["rules"]["box_range"]:
            fails.append("rules.box_range does not quote %r" % text)
    for text in CENTRAL_TEXT:
        if text not in gate["rules"]["sum_only_floors"]:
            fails.append("rules.sum_only_floors does not quote %r" % text)
    return fails


def check_rule_b(refs):
    """Radicands of each reference from the constants, against the gate's splittings and radicands."""
    fails = []
    for ref in refs:
        e = edge_from_ref(ref)
        if isinstance(ref["splittings"], dict):
            for entry in ref["splittings"].values():
                lhs, rhs = entry.split(" = ")
                if dec_fraction(rhs) != _named(lhs):
                    fails.append("%s: splitting %r is not the constant it names" % (ref["id"], entry))
            listed = [dec_fraction(v) for v in ref["radicands_with_x2"]]
        else:
            listed = [dec_fraction(v) for v in ref["splittings"]]
            if ref.get("irrational") is not True:
                fails.append("%s: floor not marked irrational" % ref["id"])
        if listed != [e.A, e.B]:
            fails.append("%s: gate radicands %s, Rule B gives %s" % (ref["id"], listed, [e.A, e.B]))
    return fails


def expected_labels(ref):
    """The in-box label and the outside label the gate writes for a reference."""
    if isinstance(ref["splittings"], list):
        return ref["edge_verdict"], ref["outside_verdict"]
    return LABEL_IN_TEXT.search(ref["in_box_side"]).group(1), LABEL_IN_TEXT.search(ref["FAIL_side"]).group(1)


# ---------------------------------------------------------------- the checks

def check_T31(refs_by_id, gate):
    fails, brackets = [], []
    probes = {p["id"]: p for p in gate["subregion_probes"]}
    for rid in ("S_min(NO, 0.0225)", "S_max(NO, 0.0225)"):
        ref = refs_by_id.get(rid)
        if ref is None:
            fails.append("%s is missing from the references" % rid)
            continue
        e = edge_from_ref(ref)
        sums = sorted({dec_fraction(probes[p]["sum_eV"]) for p in ref["probes"]})
        if len(sums) != 2 or sums[1] - sums[0] != GRID:
            fails.append("%s: its probes are not one 41-place bracket" % rid)
            continue
        lo, hi = sums
        if rule_e(lo, e.lightest, e.A, e.B) != -1 or rule_e(hi, e.lightest, e.A, e.B) != 1:
            fails.append("%s: the probe bracket is not strictly around the edge" % rid)
        brackets += sums
    endpoints = {dec_fraction(iv[k]) for iv in gate["interval_fixtures"] for k in ("sum_lo_eV", "sum_hi_eV")}
    for b in brackets:
        if b in endpoints:
            fails.append("an interval endpoint equals the bracket %s" % exact_decimal(b))
    return fails


def check_edges(gate28, gate29, refs, th, closed_for, central_closed=False):
    """T32 for the six v2.8 references and T33 for the three v2.9 references."""
    v28_ids = {r["id"] for r in gate28["boundary_references"]}
    dec_table = gate29["derived_expected"]["box_edges_decimal"]
    fails = {"T32": [], "T33": []}
    records = []
    for ref in refs:
        rid = ref["id"]
        tag = "T32" if rid in v28_ids else "T33"
        e = edge_from_ref(ref)
        lt = None if e.lightest == 0 else e.lightest
        if is_square(e.A) and is_square(e.B):
            fails[tag].append("%s: both radicands are rational squares" % rid)
        lo, hi = floor_enclosure(e)
        if lt is None:
            key = "floor_box3_report_F60" if e.corner == "min" else "floor_central_report_F60"
            F60 = dec_fraction(gate29["thresholds"][e.ordering][key])
            if not (sign_diff(F60, e) < 0 and sign_diff(F60 + SIXTY, e) > 0):
                fails[tag].append("%s: the 60-place value is not F60 < edge <= F60 + 1e-60" % rid)
        else:
            D = dec_fraction(dec_table[e.ordering][ref["lightest_eV"]]["S_" + e.corner])
            if D not in (lo, hi):
                fails[tag].append("%s: the gate's 41-place value is not a bracket end" % rid)
        inside = hi if e.corner in ("min", "best") else lo
        outside = lo if e.corner in ("min", "best") else hi
        want_in, want_out = expected_labels(ref)
        got_edge = label(e, e.ordering, lt, th, closed=closed_for.get(rid, True), central_closed=central_closed)
        got_in = label(inside, e.ordering, lt, th, central_closed=central_closed)
        try:
            got_out = label(outside, e.ordering, lt, th, central_closed=central_closed)
        except PointRule2Raise as err:   # M21 (D107): the mutated point rule 2 raises here; its exception is the recorded failure
            got_out = "%s (%s)" % (RAISE, err)
        if got_edge != want_in:
            fails[tag].append("%s: edge label %s, gate says %s" % (rid, got_edge, want_in))
        if got_in != got_edge:
            fails[tag].append("%s: in-box neighbour %s differs from the edge %s" % (rid, got_in, got_edge))
        if got_out != want_out:
            fails[tag].append("%s: outside neighbour %s, gate says %s" % (rid, got_out, want_out))
        records.append({"id": rid, "tag": tag, "lo": lo, "hi": hi, "edge_label": got_edge,
                        "in_box_label": got_in, "outside_label": got_out})
    return fails, records


def check_points(gate, th):
    """Rules 1 to 8 on every box fixture and subregion probe, against the gate's expectations."""
    fails, n = [], 0
    for fx in gate["box_fixtures"] + gate["subregion_probes"]:
        s = dec_fraction(fx["sum_eV"])
        lt = None if fx["lightest_eV"] is None else dec_fraction(fx["lightest_eV"])
        try:
            got = label(s, dispatch_ordering(fx["ordering"]), lt, th, cosmology=dispatch_cosmology(fx["cosmology"]))
        except ValueError:
            got = RAISE
        n += 1
        if got != fx["expect"]:
            fails.append("%s: label %s, gate says %s" % (fx["id"], got, fx["expect"]))
    return fails, n


def check_rows(gate, th):
    """Rules 1 to 8 on every row, against the gate's expectations (D81). Until D81 the rows were checked only by a test
    (the T25 precondition), so no mutant that moves a row reached run_checks. Returns the list of failures."""
    fails = []
    for r in gate["rows"]:
        got, _ = point_outcome(r, th)
        if got != r["expect"]:
            fails.append("%s: label %s, gate says %s" % (r["id"], got, r["expect"]))
    return fails


def _records(gate, include_raising=False):
    """Fixtures as (kind, id, ordering, lo, hi, sum_lo, sum_hi). kind is 'point' (box fixtures, rows, probes),
    'step2' (a step (ii) interval at one lightest mass, where a sum-only interval is at 0; a joint whose two
    lightest bounds are equal is also step2, since classify_interval applies) or 'joint' (lightest_lo < lightest_hi).
    A raising entry is skipped unless include_raising: the replay raises before it compares any sum (D58)."""
    out = []
    for fx in gate["box_fixtures"] + gate["rows"] + gate["subregion_probes"]:
        if not include_raising and fx.get("expect") == RAISE:
            continue
        x = lightest_of(fx)
        s = dec_fraction(fx["sum_eV"])
        out.append(("point", fx["id"], fx["ordering"], x, x, s, s))
    for iv in gate["interval_fixtures"]:
        raising = iv["expect"] == RAISE
        if raising and not include_raising:
            continue
        s_lo, s_hi = dec_fraction(iv["sum_lo_eV"]), dec_fraction(iv["sum_hi_eV"])
        if "lightest_eV" in iv:
            x = lightest_of(iv)
            out.append(("step2", iv["id"], iv["ordering"], x, x, s_lo, s_hi))
            continue
        lo_t, hi_t = iv.get("lightest_lo_eV"), iv.get("lightest_hi_eV")
        if lo_t is None or hi_t is None:
            if raising:
                continue
            raise ValueError("%s has no lightest bound and does not raise" % iv["id"])
        lo, hi = dec_fraction(lo_t), dec_fraction(hi_t)
        out.append(("step2" if lo == hi else "joint", iv["id"], iv["ordering"], lo, hi, s_lo, s_hi))
    return out


def _table_text(gate, ordering, x):
    """The gate's spelling of a lightest mass that box_edges_decimal lists, else its exact decimal."""
    for text in gate["derived_expected"]["box_edges_decimal"][ordering]:
        if dec_fraction(text) == x:
            return text
    return exact_decimal(x)


def candidate_edges(gate):
    """The (ordering, corner, lightest) edges that the non-raising expectations compare, from their own lightest
    masses (D58; 30 in v2.9). A point or step (ii) interval at x > 0 compares both corners at x. A joint compares
    its sum_hi with the min corner at lightest_lo and its sum_lo with the max corner at lightest_hi. A sum-only
    fixture compares the box floor (min corner at 0), and every non-raising fixture compares the central floor.
    box_edges_decimal is not a source: its NO 0.021 min is named by no expectation, so it is not a candidate."""
    found = {}

    def add(ordering, corner, lightest):
        key = (ordering, corner, lightest)
        if key in found:
            return
        if corner == "best":
            found[key] = central_edge(ordering)
        elif lightest == ZERO:
            found[key] = box_edge(ordering, corner, ZERO, edge_name(ordering, corner, "0"))
        else:
            found[key] = box_edge(ordering, corner, lightest,
                                  edge_name(ordering, corner, _table_text(gate, ordering, lightest)))

    for kind, fid, o, lo, hi, s_lo, s_hi in _records(gate):
        add(o, "best", ZERO)
        if kind == "joint":
            add(o, "min", lo if lo > 0 else ZERO)
            if hi > 0:
                add(o, "max", hi)
        elif lo == 0:
            add(o, "min", ZERO)
        else:
            add(o, "min", lo)
            add(o, "max", lo)
    return list(found.values())


def fixture_group(gate, ordering, lightest, corner="min"):
    """Interval spans and fixture sums that the edge (ordering, corner, lightest) is compared with (D58): the sums of
    points and step (ii) intervals at that lightest mass (both endpoints of an interval), and for a joint its sum_hi
    at lightest_lo (min corner) or its sum_lo at lightest_hi (max corner). Raising entries are excluded."""
    spans, pts = [], []
    for kind, fid, o, lo, hi, s_lo, s_hi in _records(gate):
        if o != ordering:
            continue
        if kind == "point":
            if lo == lightest:
                pts.append((s_lo, fid))
        elif kind == "step2":
            if lo == lightest:
                spans.append((s_lo, s_hi, fid))
                pts += [(s_lo, fid), (s_hi, fid)]
        elif corner == "min" and lo == lightest:
            pts.append((s_hi, fid))
        elif corner == "max" and hi == lightest:
            pts.append((s_lo, fid))
    return spans, pts


def reached_keys(gate):
    """Keys that some non-raising comparison reaches (D58). classify_joint returns FAIL_OSC on sum_hi < S_min(lightest_lo)
    before it tests sum_lo against S_max(lightest_hi) (rules.joint), so a joint's max corner is reached only when its min
    test passes. Points and step (ii) intervals reach both corners at their own mass; every non-raising fixture reaches the
    central floor, and a sum-only fixture reaches the box floor."""
    out = set()
    for kind, fid, o, lo, hi, s_lo, s_hi in _records(gate):
        out.add((o, "best", ZERO))
        if kind == "joint":
            out.add((o, "min", lo if lo > 0 else ZERO))
            if hi > 0 and sign_diff(s_hi, box_edge(o, "min", lo, "")) >= 0:
                out.add((o, "max", hi))
        elif lo == 0:
            out.add((o, "min", ZERO))
        else:
            out.add((o, "min", lo))
            out.add((o, "max", lo))
    return out


def pair_counts(gate, six_ids):
    """(edge, sum) pairs behind the T32 and T33 counts (D54, D56, D58), in four readings. A pair is a sum field of a fixture
    at an edge's own lightest mass. raw counts every expectation, raising ones included, which reproduces the gate's 218 for
    the v2.8 six and 232 for the v2.9 nine. exact drops the raising entries (I38 holds two fields at each NO 0.0225 edge, and
    the replay raises before it compares them). joint adds a joint endpoint at a reference mass: sum_hi at lightest_lo for the
    min corner, always evaluated, and sum_lo at lightest_hi for the max corner, evaluated only when the lower test passes
    (rules.joint). joint_static counts both endpoints without that test."""
    refs = {r["id"]: edge_from_ref(r).key() for r in gate["boundary_references"]}

    def own_mass(include_raising):
        counts = {}
        for kind, fid, o, lo, hi, s_lo, s_hi in _records(gate, include_raising):
            if kind != "joint":
                counts[(o, lo)] = counts.get((o, lo), 0) + (1 if kind == "point" else 2)
        return counts

    raw, exact = own_mass(True), own_mass(False)
    joint_static, joint_reached = {}, {}
    for kind, fid, o, lo, hi, s_lo, s_hi in _records(gate):
        if kind != "joint":
            continue
        lower_fails = sign_diff(s_hi, box_edge(o, "min", lo, "")) < 0
        for name, (ko, kc, kx) in refs.items():
            if ko != o:
                continue
            if kc == "min" and kx == lo:
                joint_static[name] = joint_static.get(name, 0) + 1
                joint_reached[name] = joint_reached.get(name, 0) + 1
            if kc == "max" and kx == hi:
                joint_static[name] = joint_static.get(name, 0) + 1
                if not lower_fails:
                    joint_reached[name] = joint_reached.get(name, 0) + 1
    per = {}
    for name, (o, c, x) in refs.items():
        per[name] = {"raw": raw.get((o, x), 0), "exact": exact.get((o, x), 0),
                     "joint_static": joint_static.get(name, 0), "joint_reached": joint_reached.get(name, 0)}

    def total(names):
        t = {k: sum(per[n][k] for n in names) for k in ("raw", "exact", "joint_static", "joint_reached")}
        return {"raw": t["raw"], "exact": t["exact"],
                "exact_plus_joint_reached": t["exact"] + t["joint_reached"],
                "exact_plus_joint_static": t["exact"] + t["joint_static"]}

    return {"per_reference": per, "six": total([n for n in refs if n in six_ids]), "nine": total(list(refs))}


def check_pairs(gate28, gate29):
    """The gate's own counts, in the raw reading: 218 for the v2.8 six (T32) and 232 for the v2.9 nine (T33)."""
    six_ids = [r["id"] for r in gate28["boundary_references"]]
    counts = pair_counts(gate29, six_ids)
    fails = []
    if counts["six"]["raw"] != 218:
        fails.append("v2.8 six-edge pair count is %d, T32 states 218" % counts["six"]["raw"])
    if counts["nine"]["raw"] != 232:
        fails.append("v2.9 nine-edge pair count is %d, T33 states 232" % counts["nine"]["raw"])
    return fails


# ---------------------------------------------------------------- T28, the joint rule (D60)

def outside_exit_label():
    """M40 (D122): the label of a wholly-outside exit, of classify_interval's step (i) or of the classify_joint hull. It is FAIL_OSC
    unless run_checks sets _OUTSIDE_UNRESOLVED for the M40 run, which returns UNRESOLVED_INTERVAL instead."""
    return "UNRESOLVED_INTERVAL" if _OUTSIDE_UNRESOLVED.get() else "FAIL_OSC"


def classify_interval(ordering, cosmology, sum_lo, sum_hi, lightest, th, compare_ends=True, contact="gate"):
    """rules.interval (D33, D37, D38, D40, D43; T17), steps (i) to (iii), for one sum interval at one lightest mass.
    lightest is None for a sum-only interval: its box is the floor S_min(0), and it has no upper edge.

    The checks come first: sum_lo above sum_hi raises ValueError, and so does the 3x guard on sum_hi, or on sum_lo under M29 (D115, M29 run only; equality passes;
    M28, D114, makes equality raise too, for the M28 run only). M32 (D117) makes the reversed sum check return
    UNRESOLVED_INTERVAL, for the M32 run only.
    Then (i) FAIL_OSC when sum_hi < S_min(x), or when sum_lo > S_max(x) for a box mass (UNRESOLVED_INTERVAL for the M40 run only,
    D122, through outside_exit_label). (ii) An interval that straddles
    an edge or the floor is UNRESOLVED_INTERVAL and is not clipped: sum_lo < S_min(x) <= sum_hi, or sum_lo <= S_max(x)
    < sum_hi (UNRESOLVED_BOUNDARY_OR_STRADDLE at a fixed lightest mass for the M41 run only, D123). (iii) Otherwise the point label at sum_lo when it equals the point label at sum_hi, and UNRESOLVED_INTERVAL
    when they differ (M31, D116: UNRESOLVED_BOUNDARY_OR_STRADDLE for the M31 run only). Step (iii) is sound because, inside the box for fixed ordering, cosmology and lightest mass, the
    point labels are monotone in sum. compare_ends=False is the control mutant of T17: step (iii) returns the label at
    sum_lo without comparing the two endpoints. contact is passed to each point label (M15 is contact="v21", D75). _STRADDLE_INBOX (M23, D109) makes a straddle take the
    label of its one in-box endpoint, unclipped, for the M23 run only; a straddle with no in-box endpoint stays
    UNRESOLVED_INTERVAL. M33's clip to the box edge is a different control and is not used here. _SUM_STRADDLE_LABEL (M27, D113)
    returns UNRESOLVED_INTERVAL_STRADDLE for a sum-only straddle of either sum-only floor, S_min(0) or the central floor, by Rule E
    (sum_lo < floor <= sum_hi), for the M27 run only; a fixed-mass straddle keeps UNRESOLVED_INTERVAL outside the M41 run (D123), and a step (iii) disagreement keeps it outside the M31 run (D116)."""
    one_of("ordering", ordering, ORDERINGS)
    one_of("cosmology", cosmology, COSMOLOGIES)
    one_of("contact", contact, CONTACTS)
    sum_lo = checked_input("sum_lo", sum_lo)
    sum_hi = checked_input("sum_hi", sum_hi)
    if lightest is not None:
        lightest = checked_input("lightest", lightest)
    if sum_lo > sum_hi:
        if _MALFORMED_UNRESOLVED.get():   # M32 (D117): reversed sum bounds are UNRESOLVED_INTERVAL, M32 run only
            return "UNRESOLVED_INTERVAL"
        raise ValueError("sum_lo above sum_hi")
    guard_sum = sum_lo if _SUM_LO_3X.get() else sum_hi   # M29 (D115): the fixed-lightest 3x guard reads sum_lo, M29 run only
    if lightest is not None and three_x_rejects(guard_sum, lightest):
        raise ValueError("3x guard on lightest")
    if _INTERVAL_BOXFREE.get() and lightest is not None:   # M18 (D100): no fixed-lightest box-range checks, box-free endpoints
        lo_label = label(max(sum_lo, three_x(lightest)), ordering, lightest, th, cosmology, contact=contact, box=False)
        if not compare_ends:
            return lo_label
        if label(sum_hi, ordering, lightest, th, cosmology, contact=contact, box=False) != lo_label:
            return "UNRESOLVED_BOUNDARY_OR_STRADDLE" if _STEP3_BOUNDARY_LABEL.get() else "UNRESOLVED_INTERVAL"   # M31 (D116)
        return lo_label
    floor = box_edge(ordering, "min", ZERO if lightest is None else lightest)
    top = None if lightest is None else box_edge(ordering, "max", lightest)
    if box_sign(sum_hi, floor) < 0:
        return outside_exit_label()   # M40 (D122): FAIL_OSC, or UNRESOLVED_INTERVAL under the M40 switch
    if top is not None and box_sign(sum_lo, top) > 0:
        return outside_exit_label()
    if _SUM_STRADDLE_LABEL.get() and lightest is None:   # M27 (D113): a sum-only straddle of either sum-only floor, by Rule E; M27 run only
        central = central_edge(ordering)
        if any(box_sign(sum_lo, f) < 0 <= box_sign(sum_hi, f) for f in (floor, central)):
            return "UNRESOLVED_INTERVAL_STRADDLE"
    if box_sign(sum_lo, floor) < 0 or (top is not None and box_sign(sum_hi, top) > 0):
        if _STRADDLE_INBOX.get():   # M23 (D109): the straddle takes the label of its one in-box endpoint, unclipped
            lo_in = box_sign(sum_lo, floor) >= 0 and (top is None or box_sign(sum_lo, top) <= 0)
            hi_in = box_sign(sum_hi, floor) >= 0 and (top is None or box_sign(sum_hi, top) <= 0)
            if lo_in != hi_in:   # exactly one endpoint is in the box; with neither, the straddle stays UNRESOLVED_INTERVAL
                return label(sum_lo if lo_in else sum_hi, ordering, lightest, th, cosmology, contact=contact)
        return "UNRESOLVED_BOUNDARY_OR_STRADDLE" if (_RAW_BOUNDARY_STRADDLE.get() and lightest is not None) else "UNRESOLVED_INTERVAL"   # M41 (D123): fixed lightest only, M41 run only
    # Now sum_lo >= S_min(x), and S_min(x) >= 3 x lightest (each square root in it is at least x), so label's own
    # 3x guard cannot raise at either endpoint.
    lo_label = label(sum_lo, ordering, lightest, th, cosmology, contact=contact)
    if not compare_ends:
        return lo_label
    if label(sum_hi, ordering, lightest, th, cosmology, contact=contact) != lo_label:
        return "UNRESOLVED_BOUNDARY_OR_STRADDLE" if _STEP3_BOUNDARY_LABEL.get() else "UNRESOLVED_INTERVAL"   # M31 (D116)
    return lo_label


def corner_consensus(ordering, cosmology, sum_lo, sum_hi, lightest_lo, lightest_hi, th, contact="gate"):
    """M17 (D98), the corner reading of an unequal-bounds joint, after the input checks of classify_joint. The four raw
    corners (sum_lo or sum_hi, with lightest_lo or lightest_hi) are each read by label with box=False, so the lightest-mass
    box step is removed for those reads only; the point rule is unchanged. A corner below 3 x its lightest mass is skipped,
    where label would raise its 3x guard. The joint is the common label of the corners read, and UNRESOLVED_INTERVAL when
    they differ. th=None raises TypeError."""
    if th is None:
        raise TypeError("the corner reading reads point labels, which need the thresholds th")
    labels = set()
    for s in (sum_lo, sum_hi):
        for m in (lightest_lo, lightest_hi):
            if sign_diff(s, three_x(m)) < 0:
                continue   # an infeasible corner (sum below 3 x lightest) is skipped, not raised
            labels.add(label(s, ordering, m, th, cosmology, contact=contact, box=False))
    if not labels:
        raise ValueError("no corner is feasible under sum >= 3 x lightest")
    return labels.pop() if len(labels) == 1 else "UNRESOLVED_INTERVAL"


def classify_joint(ordering, cosmology, sum_lo, sum_hi, lightest_lo, lightest_hi, guard_bound="lo", th=None,
                   contact="gate"):
    """rules.joint (D33, D37, D43, OL15), after the input checks of step 1. Raises ValueError before any label for a
    missing lightest bound, lightest_lo above lightest_hi, sum_lo above sum_hi, or sum_hi below 3 x lightest_lo
    (equality passes, unless M28 (D114) makes equality raise too for the M28 run only; the guard reads sum_lo under M29 (D115, that run only) and lightest_lo, never
    lightest_hi; guard_bound="hi" is only the M34 control of
    T28). If lightest_lo = lightest_hi the call is the interval rule at that mass (I35), which needs the thresholds
    th; th=None with equal bounds raises TypeError. Otherwise the joint is FAIL_OSC when sum_hi < S_min(lightest_lo)
    or sum_lo > S_max(lightest_hi), and UNRESOLVED_INTERVAL when neither holds. The joint text names no cosmology
    label, so a DE joint keeps these labels: cosmology is checked and not otherwise used. A joint with lightest_lo
    below lightest_hi never returns a survival or kill label (OL15). contact is passed to the interval rule when the bounds
    are equal (M15 is contact="v21", D75). _CORNER_CONSENSUS (M17, D98) replaces the rule after the equal-bounds branch by
    corner_consensus for the M17 run only, with no hull check. _JOINT_HULL_OFF (M22, D108) turns both hull exits off for the M22
    run only, so the joint returns UNRESOLVED_INTERVAL. M40 (D122) makes its two hull exits return UNRESOLVED_INTERVAL instead of
    FAIL_OSC, for the M40 run only. M32 (D117) makes its three malformed-bound checks (a missing or reversed
    lightest bound, and reversed sum bounds) return UNRESOLVED_INTERVAL, for the M32 run only. M34 (D118) makes the 3x guard
    read lightest_hi for the default guard bound, for the M34 run only; the diagnostic text keeps guard_bound."""
    one_of("ordering", ordering, ORDERINGS)
    one_of("cosmology", cosmology, COSMOLOGIES)
    one_of("guard_bound", guard_bound, GUARD_BOUNDS)
    one_of("contact", contact, CONTACTS)
    sum_lo = checked_input("sum_lo", sum_lo)
    sum_hi = checked_input("sum_hi", sum_hi)
    lightest_lo = None if lightest_lo is None else checked_input("lightest_lo", lightest_lo)
    lightest_hi = None if lightest_hi is None else checked_input("lightest_hi", lightest_hi)
    if lightest_lo is None or lightest_hi is None:
        if _MALFORMED_UNRESOLVED.get():   # M32 (D117): a missing lightest bound is UNRESOLVED_INTERVAL, M32 run only
            return "UNRESOLVED_INTERVAL"
        raise ValueError("missing lightest bound")
    if lightest_lo > lightest_hi:
        if _MALFORMED_UNRESOLVED.get():   # M32 (D117): reversed lightest bounds are UNRESOLVED_INTERVAL, M32 run only
            return "UNRESOLVED_INTERVAL"
        raise ValueError("lightest_lo above lightest_hi")
    if sum_lo > sum_hi:
        if _MALFORMED_UNRESOLVED.get():   # M32 (D117): reversed sum bounds are UNRESOLVED_INTERVAL, M32 run only
            return "UNRESOLVED_INTERVAL"
        raise ValueError("sum_lo above sum_hi")
    guard_x = lightest_lo if (guard_bound == "lo" and not _JOINT_GUARD_HI.get()) else lightest_hi   # M34 (D118): the default joint guard reads lightest_hi, M34 run only; the message keeps guard_bound
    guard_sum = sum_lo if _SUM_LO_3X.get() else sum_hi   # M29 (D115): the joint 3x guard reads sum_lo, M29 run only
    if three_x_rejects(guard_sum, guard_x):
        raise ValueError("3x guard on lightest_%s" % guard_bound)
    if lightest_lo == lightest_hi:
        if th is None:
            raise TypeError("equal lightest bounds use the interval rule, which needs the thresholds th")
        return classify_interval(ordering, cosmology, sum_lo, sum_hi, lightest_lo, th, contact=contact)
    if _CORNER_CONSENSUS.get():   # M17 (D98): the corner reading, with no hull check, for the M17 run only
        return corner_consensus(ordering, cosmology, sum_lo, sum_hi, lightest_lo, lightest_hi, th, contact=contact)
    hull_off = _JOINT_HULL_OFF.get()   # M22 (D108): both hull exits are off for the M22 run only
    if not hull_off and box_sign(sum_hi, box_edge(ordering, "min", lightest_lo, "")) < 0:
        return outside_exit_label()   # M40 (D122): FAIL_OSC, or UNRESOLVED_INTERVAL under the M40 switch
    if not hull_off and box_sign(sum_lo, box_edge(ordering, "max", lightest_hi, "")) > 0:
        return outside_exit_label()
    return "UNRESOLVED_INTERVAL"


def joint_outcome(fx, guard_bound="lo", th=None, contact="gate"):
    """classify_joint on one joint fixture: (label, None), or (RAISE, the ValueError message). The four fixture
    numbers are read before the try (D65): a string that does not parse raises here and is never recorded as the
    RAISE label that a fixture expects. Only classify_joint's own ValueError becomes RAISE."""
    if "lightest_eV" in fx:   # a single-mass interval is a joint with equal bounds (I38)
        lo = hi = dec_fraction(fx["lightest_eV"])
    else:
        lo = None if fx.get("lightest_lo_eV") is None else dec_fraction(fx["lightest_lo_eV"])
        hi = None if fx.get("lightest_hi_eV") is None else dec_fraction(fx["lightest_hi_eV"])
    sum_lo, sum_hi = dec_fraction(fx["sum_lo_eV"]), dec_fraction(fx["sum_hi_eV"])
    try:
        label = classify_joint(dispatch_ordering(fx["ordering"]), dispatch_cosmology(fx["cosmology"]), sum_lo, sum_hi, lo, hi, guard_bound=guard_bound, th=th,
                               contact=contact)
    except ValueError as err:
        return RAISE, str(err)
    return label, None


# rules.joint: "If lightest_lo = lightest_hi the call is classify_interval at that lightest mass (I35)". classify_joint
# makes that delegation after its own checks, so I35 reaches the interval step. I38 is a single-mass interval that
# rules.joint names among its raises; it raises before the delegation.
T28_EXTRA = ("I38",)


def check_T28(gate, th=None):
    """Each joint fixture, and I38, gets the label, or the raise, that its expect field names. The guard on lightest_hi
    (M34) may change the label of I42 only, which the gate names. Returns (failures, outcomes); outcomes holds each
    fixture's label, reason and M34 label."""
    th = thresholds(gate) if th is None else th
    fails, outcomes = [], {}
    for fx in gate["interval_fixtures"]:
        if fx.get("kind") != "joint" and fx["id"] not in T28_EXTRA:
            continue
        label, reason = joint_outcome(fx, th=th)
        m34_label, _ = joint_outcome(fx, guard_bound="hi", th=th)
        outcomes[fx["id"]] = {"label": label, "reason": reason, "M34_label": m34_label}
        if label != fx["expect"]:
            fails.append("%s: classify_joint gives %s, the gate expects %s" % (fx["id"], label, fx["expect"]))
    changed = sorted(k for k, v in outcomes.items() if v["M34_label"] != v["label"])
    if changed != ["I42"]:
        fails.append("the guard on lightest_hi changes %s, the gate names I42 only" % changed)
    return fails, outcomes


# ---------------------------------------------------------------- T17, the interval fixtures I01 to I18 (D73)

T17_IDS = tuple("I%02d" % i for i in range(1, 19))


def interval_outcome(fx, th, compare_ends=True, contact="gate"):
    """classify_interval on one interval fixture: (label, None), or (RAISE, the ValueError message). As in
    joint_outcome, the fixture numbers are read before the try, so a number that does not parse is never recorded as
    a RAISE label. A sum-only fixture has lightest_eV null."""
    lightest = None if fx.get("lightest_eV") is None else dec_fraction(fx["lightest_eV"])
    sum_lo, sum_hi = dec_fraction(fx["sum_lo_eV"]), dec_fraction(fx["sum_hi_eV"])
    try:
        out = classify_interval(dispatch_ordering(fx["ordering"]), dispatch_cosmology(fx["cosmology"]), sum_lo, sum_hi, lightest, th,
                                compare_ends=compare_ends, contact=contact)
    except ValueError as err:
        return RAISE, str(err)
    return out, None


def check_T17(gate, th, compare_ends=True):
    """T17 (D73): I01 to I18 hold exactly. An interval fixture goes through classify_interval, and a joint fixture
    through joint_outcome, because rules.joint is the rule for a joint. Returns (failures, outcomes), where outcomes
    holds each fixture's label and reason. compare_ends=False is the control mutant of classify_interval."""
    by_id = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    fails, outcomes = [], {}
    for fid in T17_IDS:
        if fid not in by_id:
            fails.append("%s: missing from interval_fixtures" % fid)
            continue
        fx = by_id[fid]
        if fx["kind"] == "joint":
            out, reason = joint_outcome(fx, th=th)
        elif fx["kind"] == "interval":
            out, reason = interval_outcome(fx, th, compare_ends=compare_ends)
        else:
            raise ValueError("unknown fixture kind %r" % (fx["kind"],))
        outcomes[fid] = {"label": out, "reason": reason}
        if out != fx["expect"]:
            fails.append("%s: the rule gives %s, the gate expects %s" % (fid, out, fx["expect"]))
    return fails, outcomes


# ---------------------------------------------------------------- T24, the straddles and the subregion probes (D74)

# The ten straddling intervals that the gate's T24 names (D49; I05 and I11 were added at v2.8, D51).
STRADDLES = ("I05", "I11", "I12", "I14", "I19", "I21", "I24", "I27", "I30", "I43")


def clipped_interval_outcome(fx, th):
    """The clip control of T24, which is the gate's mutant M33: a straddling interval at a fixed lightest mass is clipped
    to the closed box (to S_min(x) from below, and to S_max(x) from above) before classification. A sum-only interval is
    not clipped, because M33 names fixed lightest masses only. A clipped end moves to the 41-place enclosure of its box
    edge, just inside the box. The gate forbids clipping (T24), so this is a negative control."""
    ordering = dispatch_ordering(fx["ordering"])
    lightest = None if fx.get("lightest_eV") is None else dec_fraction(fx["lightest_eV"])
    sum_lo, sum_hi = dec_fraction(fx["sum_lo_eV"]), dec_fraction(fx["sum_hi_eV"])
    if lightest is not None:
        floor, top = box_edge(ordering, "min", lightest), box_edge(ordering, "max", lightest)
        if sign_diff(sum_lo, floor) < 0:
            sum_lo = enclosure(floor.lightest, floor.A, floor.B)[1]
        if sign_diff(sum_hi, top) > 0:
            sum_hi = enclosure(top.lightest, top.A, top.B)[0]
    try:
        out = classify_interval(ordering, dispatch_cosmology(fx["cosmology"]), sum_lo, sum_hi, lightest, th)
    except ValueError as err:
        return RAISE, str(err)
    return out, None


def point_outcome(p, th, contact="gate"):
    """The label of a point (a subregion probe, a box fixture or a row) under rules 1 to 8: (label, None), or (RAISE, the
    ValueError message). The sum is read before the try, as in joint_outcome. contact="v21" is M15 (D75)."""
    lightest = None if p.get("lightest_eV") is None else dec_fraction(p["lightest_eV"])
    s = dec_fraction(p["sum_eV"])
    try:
        out = label(s, dispatch_ordering(p["ordering"]), lightest, th, dispatch_cosmology(p["cosmology"]), contact=contact)
    except ValueError as err:
        return RAISE, str(err)
    return out, None


def inside_parent(p, parent):
    """A probe lies in its parent interval: the same ordering, cosmology and lightest mass, and sum_lo <= sum <= sum_hi."""
    if p["ordering"] != parent["ordering"] or p["cosmology"] != parent["cosmology"]:
        return False
    p_light = None if p.get("lightest_eV") is None else dec_fraction(p["lightest_eV"])
    parent_light = None if parent.get("lightest_eV") is None else dec_fraction(parent["lightest_eV"])
    if p_light != parent_light:
        return False
    s = dec_fraction(p["sum_eV"])
    return dec_fraction(parent["sum_lo_eV"]) <= s <= dec_fraction(parent["sum_hi_eV"])


def check_T24(gate, th, clip=False):
    """T24 (D74): each straddling interval reads UNRESOLVED_INTERVAL, which the gate expects, and no verdict is clipped.
    Each subregion probe gives its stated verdict under the reference, and lies inside its parent interval. clip=True is
    the control M33: each fixed-lightest straddle is clipped before classification, and the check then fails on the
    straddles whose verdict moves. Returns (failures, outcomes),
    where outcomes holds the straddles and the probes, each with its label and reason."""
    by_id = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    fails = []
    outcomes = {"straddles": {}, "probes": {}}
    for fid in STRADDLES:
        fx = by_id[fid]
        out, reason = clipped_interval_outcome(fx, th) if clip else interval_outcome(fx, th)
        outcomes["straddles"][fid] = {"label": out, "reason": reason}
        if fx["expect"] != "UNRESOLVED_INTERVAL" or out != fx["expect"]:
            fails.append("%s: the rule gives %s, the gate expects %s" % (fid, out, fx["expect"]))
    for p in gate["subregion_probes"]:
        out, reason = point_outcome(p, th)
        inside = inside_parent(p, by_id[p["parent"]])
        outcomes["probes"][p["id"]] = {"label": out, "reason": reason, "inside_parent": inside}
        if out != p["expect"]:
            fails.append("%s: the reference gives %s, the probe expects %s" % (p["id"], out, p["expect"]))
        if not inside:
            fails.append("%s: not inside its parent %s" % (p["id"], p["parent"]))
    return fails, outcomes


# ---------------------------------------------------------------- T23, the guard on the eight fixtures (D101)

T23_PATHS = (("B25", "point"), ("B26", "point"), ("I32", "interval"), ("I33", "interval"), ("I34", "joint"),
             ("I35", "joint"), ("I36", "interval"), ("I37", "joint"))
# The mass that guards each window (M29): I36 has one lightest mass, and classify_joint guards I37 with lightest_lo.
T23_WINDOW_MASS = {"I36": "lightest_eV", "I37": "lightest_lo_eV"}


def check_T23(gate, th):
    """T23 (D101), the gate's guard clause: "B25, B26, I32 to I37 hold exactly; I36 and I37 require no raise when sum_lo
    < 3 x lightest <= sum_hi (M29)". Each fixture goes through the path its kind names: point_outcome for B25 and B26,
    interval_outcome for I32, I33 and I36, and joint_outcome for I34, I35 and I37. Its label must equal its expect field
    exactly. For I36 and I37 the window must hold on the fixture, read with the mass that the guard uses (lightest_eV, and
    lightest_lo_eV for I37), and the label must not be RAISE. The reference rule is read (compare_ends True and the gate's
    contact), as check_T28 reads its joints, so the M13 control stays with T17. Returns (failures, record)."""
    boxes = {p["id"]: p for p in gate["box_fixtures"]}
    intervals = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    fails, outcomes, windows = [], {}, {}
    for fid, path in T23_PATHS:
        if path == "point":
            if fid not in boxes:
                fails.append("%s: missing from box_fixtures" % fid)
                continue
            fx = boxes[fid]
            label_out, reason = point_outcome(fx, th)
        else:
            if fid not in intervals:
                fails.append("%s: missing from interval_fixtures" % fid)
                continue
            fx = intervals[fid]
            if fx.get("kind") != path:
                fails.append("%s: kind is %r, T23 reads it as %s" % (fid, fx.get("kind"), path))
                continue
            if path == "interval":
                label_out, reason = interval_outcome(fx, th)
            else:
                label_out, reason = joint_outcome(fx, th=th)
        expect = fx.get("expect")
        outcomes[fid] = {"path": path, "label": label_out, "reason": reason, "expect": expect,
                         "holds": label_out == expect}
        if label_out != expect:
            fails.append("%s: the rule gives %s, the gate expects %s" % (fid, label_out, expect))
        if fid in T23_WINDOW_MASS:
            guard_field = T23_WINDOW_MASS[fid]
            lo, hi = dec_fraction(fx["sum_lo_eV"]), dec_fraction(fx["sum_hi_eV"])
            guard = dec_fraction(fx[guard_field])
            in_window = lo < 3 * guard <= hi
            no_raise = label_out != RAISE
            windows[fid] = {"guard_field": guard_field, "sum_lo_eV": str(fx["sum_lo_eV"]),
                            "guard_mass_eV": str(fx[guard_field]), "sum_hi_eV": str(fx["sum_hi_eV"]),
                            "in_window": in_window, "no_raise": no_raise}
            if not in_window:
                fails.append("%s: sum_lo %s < 3 x %s %s <= sum_hi %s does not hold"
                             % (fid, fx["sum_lo_eV"], guard_field, fx[guard_field], fx["sum_hi_eV"]))
            if not no_raise:
                fails.append("%s: the window fixture raises, which T23 forbids" % fid)
    return fails, {"outcomes": outcomes, "windows": windows}


# ---------------------------------------------------------------- T31_partition, the straddles as a partition (D102)

# Calcite's partition invariant (board 2494, D53) for the two straddling fixtures of the v2.8 gate. Each interval is cut at
# its breakpoints into alternating point cells and open cells. A breakpoint is ("rat", text), an exact decimal, or
# ("edge", corner), the 0.0225 box edge of that corner, which is irrational and so equals no decimal. A cell is
# (lo, lo closed, hi, hi closed, verdict, sample) over breakpoint indices: a point cell is closed at both ends of one
# breakpoint, and an open cell is open at both ends of one gap and carries an exact rational sample inside it.
PARTITION_SPECS = {
    "I19": {
        # the lower breakpoint is 3 x lightest = 0.0675, the feasible floor: the sum 0.060 raises under rule 1 (D37)
        "bp": (("rat", "0.0675"), ("edge", "min"), ("rat", "0.1009")),
        "cells": ((0, True, 0, True, "FAIL_OSC", None),
                  (0, False, 1, False, "FAIL_OSC", "0.07"),
                  (1, True, 1, True, "SURVIVES_OSC_LCDM", None),
                  (1, False, 2, False, "SURVIVES_OSC_LCDM", "0.10088"),
                  (2, True, 2, True, "SURVIVES_OSC_LCDM", None)),
    },
    "I43": {
        "bp": (("rat", "0.1005"), ("edge", "min"), ("rat", "0.101"), ("edge", "max"), ("rat", "0.1025")),
        "cells": ((0, True, 0, True, "FAIL_OSC", None),
                  (0, False, 1, False, "FAIL_OSC", "0.1007"),
                  (1, True, 1, True, "SURVIVES_OSC_LCDM", None),
                  (1, False, 2, False, "SURVIVES_OSC_LCDM", "0.10087"),
                  (2, True, 2, True, "UNRESOLVED_CONTACT", None),
                  (2, False, 3, False, "UNRESOLVED_CONVENTION", "0.1015"),
                  (3, True, 3, True, "UNRESOLVED_CONVENTION", None),
                  (3, False, 4, False, "FAIL_OSC", "0.1024"),
                  (4, True, 4, True, "FAIL_OSC", None)),
    },
}
# An edge has no decimal of its own, so its breakpoint takes the verdict of its 41-place neighbour inside the box (the
# ceiling of S_min, the floor of S_max). The neighbour on the other side is FAIL_OSC.
PARTITION_IN_BOX = {"min": ("ceiling", "SURVIVES_OSC_LCDM"), "max": ("floor", "UNRESOLVED_CONVENTION")}


def partition_covers(cell, j):
    """Whether breakpoint index j lies in the cell, given its end indices and whether each end is closed."""
    lo, lo_closed, hi, hi_closed = cell[0], cell[1], cell[2], cell[3]
    return (j > lo or (j == lo and lo_closed)) and (j < hi or (j == hi and hi_closed))


def partition_coverage_ok(cells, n):
    """Every breakpoint index from 0 to n - 1 lies in exactly one cell."""
    return all(sum(1 for c in cells if partition_covers(c, j)) == 1 for j in range(n))


def _partition_cmp(s, bp, edges):
    """-1 below the breakpoint, 0 at it, +1 above. A rational breakpoint is compared exactly; an edge is read by Rule E,
    and no rational sum equals the irrational edge."""
    if bp[0] == "rat":
        q = dec_fraction(bp[1])
        return (s > q) - (s < q)
    e = edges[bp[1]]
    return rule_e(s, e.lightest, e.A, e.B)


def partition_in_cell(s, bps, cell, edges):
    """Whether the rational sum s lies in the cell, read against its two breakpoints with each end as marked."""
    lower = _partition_cmp(s, bps[cell[0]], edges)
    upper = _partition_cmp(s, bps[cell[2]], edges)
    return (lower == 1 or (lower == 0 and cell[1])) and (upper == -1 or (upper == 0 and cell[3]))


def _partition_label(text, template, th):
    """The reference label of a decimal sum on the template's ordering, cosmology and fixed lightest mass."""
    return point_outcome(dict(template, sum_eV=text), th)[0]


def check_T31_partition(gate, th):
    """T31_partition (D102): calcite's partition invariant (board 2494, D53) on the v2.8 gate, the lane's handoff check for
    T31. The edges are irrational, so each is read at its certified 41-place bracket (enclosure, by Rule E): the in-box
    neighbour gives the verdict of the edge breakpoint, and the outside neighbour is FAIL_OSC. For I19 and I43 the
    breakpoints increase, each edge lying on its stated side of the rationals by Rule E; the cells run from the first
    breakpoint to the last, point cells closed and open cells open at both ends; each point cell has the reference verdict
    at its breakpoint, and each open cell has it at a rational sample inside the cell; every breakpoint lies in exactly one
    cell; each subregion probe of the interval selects exactly one cell, whose verdict is its expect and which the reference
    gives; and every single inclusion flip (a point cell dropped, or an open cell closed at one end) breaks the one-cell
    rule. Nothing is written. Returns (failures, record)."""
    fails = []
    intervals = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    refs = {r["id"]: r for r in gate["boundary_references"]}
    edges, brackets = {}, {}
    for corner in ("min", "max"):
        ref_id = "S_%s(NO, 0.0225)" % corner
        if ref_id not in refs:
            fails.append("%s is missing from boundary_references" % ref_id)
            continue
        e = edge_from_ref(refs[ref_id])
        lo, hi = enclosure(e.lightest, e.A, e.B)
        edges[corner] = e
        # 41 places as the gate prints them: exact_decimal would drop the trailing zero of the S_min ceiling
        brackets[corner] = {"floor": fixed_decimal(lo, PLACES), "ceiling": fixed_decimal(hi, PLACES)}
    if len(edges) < 2:
        return fails, {}
    edge_label, edge_record = {}, {}
    for corner, (side, expect) in PARTITION_IN_BOX.items():
        e = edges[corner]
        template = {"ordering": e.ordering, "cosmology": "LCDM", "lightest_eV": exact_decimal(e.lightest)}
        outside = "floor" if side == "ceiling" else "ceiling"
        in_label = _partition_label(brackets[corner][side], template, th)
        out_label = _partition_label(brackets[corner][outside], template, th)
        edge_label[corner] = in_label
        edge_record[corner] = {"floor": brackets[corner]["floor"], "ceiling": brackets[corner]["ceiling"],
                               "in_box_side": side, "in_box_label": in_label, "outside_label": out_label}
        if in_label != expect:
            fails.append("S_%s: the in-box neighbour (%s) gives %s, not %s" % (corner, side, in_label, expect))
        if out_label != "FAIL_OSC":
            fails.append("S_%s: the outside neighbour (%s) gives %s, not FAIL_OSC" % (corner, outside, out_label))
    record, probes_total, probes_ok, flips_total, flips_caught = {}, 0, 0, 0, 0
    for name, spec in PARTITION_SPECS.items():
        if name not in intervals:
            fails.append("%s is missing from interval_fixtures" % name)
            continue
        fx = intervals[name]
        template = {"ordering": fx["ordering"], "cosmology": fx["cosmology"], "lightest_eV": fx["lightest_eV"]}
        bps, cells, n = spec["bp"], spec["cells"], len(spec["bp"])
        light = dec_fraction(fx["lightest_eV"])
        if any(edges[bp[1]].lightest != light or edges[bp[1]].ordering != fx["ordering"]
               for bp in bps if bp[0] == "edge"):
            fails.append("%s: an edge is not on the fixture's ordering and lightest mass" % name)
        bp_labels = [edge_label[bp[1]] if bp[0] == "edge" else _partition_label(bp[1], template, th) for bp in bps]
        rats = [dec_fraction(bp[1]) for bp in bps if bp[0] == "rat"]
        if not all(a < b for a, b in zip(rats, rats[1:])):
            fails.append("%s: the rational breakpoints do not increase" % name)
        for k, bp in enumerate(bps):
            if bp[0] != "edge":
                continue
            for m, other in enumerate(bps):
                if other[0] == "rat" and _partition_cmp(dec_fraction(other[1]), bp, edges) != (-1 if m < k else 1):
                    fails.append("%s: breakpoint %s is not on its stated side of the edge %s" % (name, other[1], bp[1]))
        if not (cells[0][0] == 0 and cells[-1][2] == n - 1
                and all(cells[i][2] == cells[i + 1][0] for i in range(len(cells) - 1))):
            fails.append("%s: the cells do not run from the first breakpoint to the last" % name)
        cells_rec = []
        for idx, c in enumerate(cells):
            if not ((c[0] == c[2] and c[1] and c[3]) or (c[2] == c[0] + 1 and not c[1] and not c[3])):
                fails.append("%s: cell %d has the wrong ends for its kind" % (name, idx))
            if c[0] == c[2]:
                ref, sample, inside = bp_labels[c[0]], None, True
            else:
                sample = c[5]
                inside = partition_in_cell(dec_fraction(sample), bps, c, edges)
                ref = _partition_label(sample, template, th)
            holds = inside and ref == c[4]
            if not holds:
                fails.append("%s: cell %d has verdict %s, the reference gives %s, inside %s" % (name, idx, c[4], ref, inside))
            cells_rec.append({"lo": c[0], "lo_closed": c[1], "hi": c[2], "hi_closed": c[3], "verdict": c[4],
                              "reference": ref, "sample": sample, "inside": inside, "holds": holds})
        if not partition_coverage_ok(cells, n):
            fails.append("%s: a breakpoint lies in no cell, or in more than one" % name)
        probes_rec = {}
        for p in [p for p in gate["subregion_probes"] if p["parent"] == name]:
            probes_total += 1
            hits = [k for k, c in enumerate(cells) if partition_in_cell(dec_fraction(p["sum_eV"]), bps, c, edges)]
            ref = point_outcome(p, th)[0]
            verdict = cells[hits[0]][4] if len(hits) == 1 else None
            ok = len(hits) == 1 and verdict == p["expect"] and ref == p["expect"]
            if ok:
                probes_ok += 1
            else:
                fails.append("%s: probe %s selects cells %s, verdict %s, reference %s, expected %s"
                             % (name, p["id"], hits, verdict, ref, p["expect"]))
            probes_rec[p["id"]] = {"sum_eV": str(p["sum_eV"]), "cells": hits, "cell_verdict": verdict,
                                   "reference": ref, "expect": p["expect"], "holds": ok}
        caught = total = 0
        for k, c in enumerate(cells):
            if c[0] == c[2]:
                variants = [(c[0], False, c[2], False)]
            else:
                variants = [(c[0], True, c[2], c[3]), (c[0], c[1], c[2], True)]
            for var in variants:
                total += 1
                mutated = list(cells)
                mutated[k] = var + (c[4], c[5])
                if not partition_coverage_ok(mutated, n):
                    caught += 1
        if caught != total:
            fails.append("%s: %d of %d inclusion flips do not break the one-cell rule" % (name, total - caught, total))
        flips_total += total
        flips_caught += caught
        bp_rec = []
        for bp, lab in zip(bps, bp_labels):
            item = {"kind": bp[0], "reference": lab}
            item["decimal" if bp[0] == "rat" else "corner"] = bp[1]
            bp_rec.append(item)
        record[name] = {"breakpoints": bp_rec, "cells": cells_rec, "probes": probes_rec,
                        "flips": {"total": total, "caught": caught}}
    return fails, {"intervals": record, "edges": edge_record, "probes": probes_total, "probes_holding": probes_ok,
                   "flips": {"total": flips_total, "caught": flips_caught}}


# ---------------------------------------------------------------- T31_handoff, the handoff by reference (D103)

HANDOFF_BOX_KEYS = ("name", "rule", "ordering", "lightest_eV", "corner", "inclusion")
HANDOFF_FLOOR_KEYS = ("name", "rule", "ordering", "lightest_eV", "corner", "kind")
HANDOFF_GATES = ("design_gate_v2_8.json", "design_gate_v2_9.json")
DECIMAL_TAIL = re.compile(r"[0-9]\.[0-9]{13,}")


def _is_box(ref):
    """A rules.box_range edge names its radicands in radicands_with_x2; a sum-only floor lists them as splittings."""
    return isinstance(ref["splittings"], dict)


def _gate_radicands(ref):
    texts = ref["radicands_with_x2"] if _is_box(ref) else ref["splittings"]
    return [dec_fraction(text) for text in texts]


def handoff_record(ref):
    """The record a handoff carries for one boundary (D50, T31): its name, rule, ordering, lightest mass and corner, and
    for a rules.box_range edge its inclusion, which is closed when the gate's in-box side is closed and its fail side is
    open, or for a sum-only floor its kind. The record holds no endpoint and no bracket."""
    rec = {"name": ref["id"], "rule": ref["rule"], "ordering": ref["ordering"],
           "lightest_eV": ref["lightest_eV"], "corner": ref["corner"]}
    if _is_box(ref):
        closed = ref["in_box_side"].startswith("closed:") and ref["FAIL_side"].startswith("open:")
        rec["inclusion"] = "closed" if closed else "unstated"
    else:
        rec["kind"] = ref["kind"]
    return rec


def handoff_object(gate28, gate29):
    """The handoff the reproduce step builds: the records of each gate, in the gate's own order. Nothing is written."""
    return {HANDOFF_GATES[0]: [handoff_record(r) for r in gate28["boundary_references"]],
            HANDOFF_GATES[1]: [handoff_record(r) for r in gate29["boundary_references"]]}


def check_T31_handoff(handoff, gate28, gate29):
    """T31_handoff (D103): a handoff carries each boundary of the v2.8 and v2.9 gates by reference and never as a decimal
    (D50, T31). Each gate's records are exactly that gate's boundaries, and each record equals the record its entry gives:
    the same keys with the same values, so no endpoint field can ride along. The record alone is sufficient: edge_from_ref
    rebuilds the edge from the record's name, ordering, lightest mass and corner, the rebuilt radicands are the gate's, and
    the 41-place bracket of the edge is certified by Rule E. The serialized handoff holds no decimal with 13 or more places
    after the point and none of the brackets. A boundary named by both gates has one record in both. Returns the failures;
    nothing is written."""
    fails = []
    gates = {HANDOFF_GATES[0]: gate28, HANDOFF_GATES[1]: gate29}
    if sorted(handoff) != sorted(HANDOFF_GATES):
        fails.append("the handoff does not carry exactly the two gates")
    text = json.dumps(handoff, sort_keys=True, ensure_ascii=True, allow_nan=False)
    if DECIMAL_TAIL.search(text):
        fails.append("the handoff carries a decimal with 13 or more places after the point")
    brackets, by_name = set(), {}
    for gate_name, gate in gates.items():
        refs = {r["id"]: r for r in gate["boundary_references"]}
        records = handoff.get(gate_name, [])
        if sorted(str(rec.get("name")) for rec in records) != sorted(refs):
            fails.append("%s: the handoff does not carry exactly its boundaries" % gate_name)
        for rec in records:
            name = rec.get("name")
            ref = refs.get(name)
            if ref is None:
                continue
            if rec != handoff_record(ref):
                fails.append("%s: %s is not its gate boundary by reference" % (gate_name, name))
                continue
            if by_name.setdefault(name, rec) != rec:
                fails.append("%s: the two gates give different records" % name)
                continue
            e = edge_from_ref({"id": name, "corner": rec["corner"], "ordering": rec["ordering"],
                               "lightest_eV": rec["lightest_eV"]})
            if [e.A, e.B] != _gate_radicands(ref):
                fails.append("%s: the record does not rebuild the gate's radicands" % name)
                continue
            try:
                lo, hi = enclosure(e.lightest, e.A, e.B)
            except ArithmeticError:
                fails.append("%s: no certified 41-place bracket" % name)
                continue
            brackets.update((fixed_decimal(lo, PLACES), fixed_decimal(hi, PLACES)))
    for b in sorted(brackets):
        if b in text:
            fails.append("the handoff carries the 41-place bracket %s" % b)
    return fails


# ---------------------------------------------------------------- T25, the M15 flip set (D75)

def fixture_outcome(fx, th, contact="gate"):
    """The label (or RAISE) of one interval fixture, read as check_T17 reads it: a joint through joint_outcome and an
    interval through interval_outcome. The gate's kinds are 'interval' and 'joint' only; any other kind raises."""
    if fx.get("kind") == "joint":
        return joint_outcome(fx, th=th, contact=contact)
    if fx.get("kind") == "interval":
        return interval_outcome(fx, th, contact=contact)
    raise ValueError("unknown fixture kind %r" % (fx.get("kind"),))


def v21_rules(s, lightest, ordering, cosmology, th21):
    """The v2.1 gate's evaluation rules 4 to 7, read as written in design_gate_v2_1.json (rules.evaluation_order): DE gives
    UNRESOLVED_DE; a sum above kill_sum, or a lightest mass above kill_lightest, is KILLED_OSC_95 (both strict, so an exact
    kill edge does not kill); a sum above the survival edge is UNRESOLVED_CONVENTION; otherwise SURVIVES. Rules 1 to 3
    (validation and the floors) are the same in v2.1 and v2.9 and are not repeated here."""
    if cosmology == "DE":
        return "UNRESOLVED_DE"
    t = th21[ordering]
    if sign_diff(s, t["kill_sum"]) > 0 or (lightest is not None and lightest > t["kill_lightest"]):
        return "KILLED_OSC_95"
    if sign_diff(s, t["survival"]) > 0:
        return "UNRESOLVED_CONVENTION"
    return "SURVIVES_OSC_LCDM"


def contact_flips(gate, th):
    """T25 (D75): the expectations that change when the v2.1 contact rule is restored in full (M15). Each row and each
    interval fixture is labelled twice, under the gate's contact rule and under M15 (contact="v21"). The result holds only
    the fixtures whose label changes, each with the gate's label, the M15 label and the gate's expectation. The box
    fixtures and subregion probes are labelled the same way, as information: T25's scope is the rows and the intervals.
    Nothing is written into the gate (D42)."""
    out = {"rows": {}, "intervals": {}, "box_fixtures_and_probes": {}}
    for key, fixtures in (("rows", gate["rows"]),
                          ("box_fixtures_and_probes", gate["box_fixtures"] + gate["subregion_probes"])):
        for fx in fixtures:
            base, _ = point_outcome(fx, th)
            m15, _ = point_outcome(fx, th, contact="v21")
            if base != m15:
                out[key][fx["id"]] = {"gate": base, "M15": m15, "expect": fx["expect"]}
    for fx in gate["interval_fixtures"]:
        base, _ = fixture_outcome(fx, th)
        m15, _ = fixture_outcome(fx, th, contact="v21")
        if base != m15:
            out["intervals"][fx["id"]] = {"gate": base, "M15": m15, "expect": fx["expect"]}
    return out


# ---------------------------------------------------------------- T14, the flags (D76)

FLAG_TEXT = re.compile(r"sum > ([0-9]+(?:\.[0-9]+)?) eV")
FLAG_READING = ("rules.flags: a flag is set when sum_eV is strictly above its threshold; it is independent of the "
                "disposition and never kills (D76)")
# the four boundary rows: the sum each carries, the flag the gate names for it, and the value that flag must have
FLAG_BOUNDARY = {"R24": ("0.126", "flag_w0wa_desy5_fc_0p126", False),
                 "R25": ("0.1261", "flag_w0wa_desy5_fc_0p126", True),
                 "R26": ("0.177", "flag_w0wa_fc_0p177", False),
                 "R27": ("0.1771", "flag_w0wa_fc_0p177", True)}
# gate M14: the two named flags with >= in place of >; the gate says that the rows which change are R24 and R26
M14_FLAGS = ("flag_w0wa_desy5_fc_0p126", "flag_w0wa_fc_0p177")
M14_GATE_ROWS = ["R24", "R26"]
# M7 (D87): the Feldman-Cousins 0.053 eV flag. The mutant moves it to its target for T14 only, and no label reads a flag.
M7_FLAG = "flag_fc_0p053"


def flag_thresholds(gate):
    """The seven thresholds of rules.flags, each read from its definition (the sum named in the text). The spelling in
    the flag's name (0p126 for 0.126) must agree with its definition, or the flag is refused (D76)."""
    out = {}
    for name, text in gate["flags"].items():
        found = FLAG_TEXT.search(text)
        if found is None:
            raise ValueError("no threshold in the definition of " + name)
        th = dec_fraction(found.group(1))
        spelled = Fraction(name.rsplit("_", 1)[-1].replace("p", "."))
        if th != spelled:
            raise ValueError("%s: the definition gives %s, the name gives %s" % (name, th, spelled))
        out[name] = th
    return out


def strict_flags(s, th_by_flag):
    """rules.flags for one sum (a Fraction): each flag is set when the sum is strictly above its threshold. No label
    reads a flag, so a flag never kills. M14 (D124): under the M14 run only, the two named flags are set at or above their
    threshold, in both the per-row and the boundary evaluations of check_T14 (calcite #12306)."""
    nonstrict = _NONSTRICT_FLAGS.get()
    return {name: (s >= th if (nonstrict and name in M14_FLAGS) else s > th) for name, th in th_by_flag.items()}


def check_T14(gate, override=None):
    """T14 (D76). Returns (failures, record); nothing is written. Every flag of every row follows the strict rule. The
    four boundary rows carry the sums the gate names, and each named flag is off at its threshold and on one step above
    it, both as the gate tabulates them and by the rule itself. The non-strict reading of the two named flags (M14, a
    control) changes exactly the rows the gate names. override (M7, D87) replaces named thresholds for this call only;
    None reads the gate's own thresholds, and an unknown flag name is refused."""
    th = flag_thresholds(gate)
    if override is not None:
        unknown = sorted(set(override) - set(th))
        if unknown:
            raise KeyError(unknown)
        th = {name: override.get(name, value) for name, value in th.items()}
    names = sorted(th)
    fails = []
    for r in gate["rows"]:
        if sorted(r["flags"]) != names:
            fails.append("%s: its flag names differ from the gate's definitions" % r["id"])
            continue
        want = strict_flags(dec_fraction(r["sum_eV"]), th)
        for name in names:
            if r["flags"][name] != want[name]:
                fails.append("%s %s: gate says %s, the strict rule gives %s"
                             % (r["id"], name, r["flags"][name], want[name]))
    rows = {r["id"]: r for r in gate["rows"]}
    boundary = {}
    for rid, (text, name, value) in FLAG_BOUNDARY.items():
        r = rows.get(rid)
        if r is None or dec_fraction(r["sum_eV"]) != Fraction(text):
            fails.append("%s does not carry the sum %s" % (rid, text))
            continue
        rule = strict_flags(Fraction(text), th)[name]
        if rule != value or r["flags"][name] != value:
            fails.append("%s %s at %s: the gate says %s, the rule gives %s, the table says %s"
                         % (rid, name, text, r["flags"][name], rule, value))
        boundary[rid] = {"sum_eV": text, "flag": name, "set": value}
    changed = sorted([r["id"], name] for r in gate["rows"] for name in M14_FLAGS
                     if (dec_fraction(r["sum_eV"]) >= th[name]) != r["flags"][name])
    changed_rows = sorted({rid for rid, _ in changed})
    if changed_rows != M14_GATE_ROWS:
        fails.append("M14 control changes %s, the gate says %s" % (changed_rows, M14_GATE_ROWS))
    record = {"reading": FLAG_READING,
              "thresholds_eV": {name: exact_decimal(th[name]) for name in names},
              "rows_checked": len(gate["rows"]),
              "flags_checked": len(gate["rows"]) * len(names),
              "boundary": boundary,
              "M14_non_strict_changes": changed,
              "M14_gate_rows": M14_GATE_ROWS}
    return fails, record


def footprint_evidence(e, spans, pts):
    """Why an edge is in the footprint: the ids of the step (ii) intervals it crosses (lo < edge < hi),
    and the ids of the fixtures whose sums lie within NEAR of it."""
    crossing = sorted(i for lo, hi, i in spans if sign_diff(lo, e) < 0 and sign_diff(hi, e) > 0)
    near = sorted({i for s, i in pts if sign_diff(s - NEAR, e) <= 0 and sign_diff(s + NEAR, e) >= 0})
    return crossing, near


def min_gap(e, pts):
    """Smallest distance from the edge to a fixture sum of its group, with that fixture's id."""
    if not pts:
        return None, None
    lo, hi = floor_enclosure(e)
    mid = (lo + hi) / 2
    return min(((abs(s - mid), fid) for s, fid in pts), key=lambda t: t[0])


def check_T34(gate, refs):
    """Footprint of the candidate edges against the reference list (a kill check), and the printed
    1.6305e-4 gap bound for the non-footprint edges (a claim, reported but not a kill check)."""
    footprint_fails, claim_fails, rows = [], [], []
    footprint, evidence = [], {}
    for e in candidate_edges(gate):
        spans, pts = fixture_group(gate, e.ordering, e.lightest, e.corner)
        crossing, near = footprint_evidence(e, spans, pts)
        hit = bool(crossing or near)
        gap, fid = (None, None) if hit else min_gap(e, pts)
        detail = None
        if hit:
            footprint.append(e)
            detail = (crossing, near)
            evidence[e.name] = detail
        rows.append((e, hit, gap, fid, detail))
    names = sorted(e.name for e in footprint)
    want = sorted(r["id"] for r in refs)
    if names != want:
        footprint_fails.append("footprint %s differs from the references %s" % (names, want))
    crossings = sorted({i for c, _ in evidence.values() for i in c})
    if crossings != sorted(EXPECTED_CROSSINGS):
        footprint_fails.append("crossing intervals %s, T34 names %s" % (crossings, sorted(EXPECTED_CROSSINGS)))
    no_crossing = sorted(n for n, (c, _) in evidence.items() if not c)
    if no_crossing != ["S_min(IO, 0.0225)"]:
        footprint_fails.append("footprint edges with no crossing are %s, T34 names S_min(IO, 0.0225)" % no_crossing)
    io_near = evidence.get("S_min(IO, 0.0225)", ([], []))[1]
    if io_near != ["B05", "B06"]:
        footprint_fails.append("S_min(IO, 0.0225) near-ties are %s, T34 names B05 and B06" % io_near)
    for e, hit, gap, fid, _ in rows:
        if not hit and gap is not None and gap < MIN_GAP:
            claim_fails.append("%s: nearest fixture %s is %s eV away, below the printed 1.6305e-4"
                               % (e.name, fid, fixed_decimal(gap, 12)))
    return footprint_fails, claim_fails, rows


def uncovered_lightests(gate):
    """Lightest masses at which a reached comparison happens (reached_keys) and that box_edges_decimal does not list.
    A mass that only names a joint's hull end which no comparison reaches (I42's upper end) is not counted (D59)."""
    table = gate["derived_expected"]["box_edges_decimal"]
    listed = {(o, dec_fraction(t)) for o in table for t in table[o]}
    out = {(o, exact_decimal(x)) for o, _corner, x in reached_keys(gate) if x > 0 and (o, x) not in listed}
    return sorted(out)


# ---------------------------------------------------------------- T21, the sum-only floors (D77)

T21_STEP = Fraction(1, 10 ** 24)
T21_READING = ("rules.sum_only_floors (T21, D77): F60 < F <= F60 + 1e-60 and L24 < F <= H24 with H24 = L24 + 1e-24, "
               "both by Rule E at lightest mass 0; the sums of B17 to B24 and I20 to I31 are the points of these brackets")
# box fixture -> (ordering, floor, k): the sum L24 + k * 1e-24, so k = 0 is the lower bracket end and k = 1 the upper
T21_BOX = {"B17": ("NO", "floor_box3", 0), "B18": ("NO", "floor_box3", 1),
           "B19": ("NO", "floor_central", 0), "B20": ("NO", "floor_central", 1),
           "B21": ("IO", "floor_box3", 0), "B22": ("IO", "floor_box3", 1),
           "B23": ("IO", "floor_central", 0), "B24": ("IO", "floor_central", 1)}
# interval fixture -> (ordering, floor, lower k, upper k): one 1e-24 step, wholly below, across or above a bracket
T21_INTERVAL = {"I20": ("NO", "floor_box3", -1, 0), "I21": ("NO", "floor_box3", 0, 1),
                "I22": ("NO", "floor_box3", 1, 2), "I23": ("NO", "floor_central", -1, 0),
                "I24": ("NO", "floor_central", 0, 1), "I25": ("NO", "floor_central", 1, 2),
                "I26": ("IO", "floor_box3", -1, 0), "I27": ("IO", "floor_box3", 0, 1),
                "I28": ("IO", "floor_box3", 1, 2), "I29": ("IO", "floor_central", -1, 0),
                "I30": ("IO", "floor_central", 0, 1), "I31": ("IO", "floor_central", 1, 2)}
POINT_NAME = {-1: "L24 - 1e-24", 0: "L24", 1: "H24", 2: "H24 + 1e-24"}


def places_exactly(text, places):
    """True when text is digits and a decimal point, with exactly the given number of digits after the point."""
    return re.fullmatch(r"[0-9]+\.[0-9]{%d}" % places, text) is not None


def sum_only_edge(ordering, kind):
    """The sum-only floor at lightest mass 0 (rules.sum_only_floors): the 3-sigma box corner, or the best-fit splittings."""
    if kind == "floor_box3":
        return box_edge(ordering, "min", ZERO, "%s box3 floor" % ordering)
    return central_edge(ordering)


def check_T21(gate):
    """T21 (D77). Returns (failures, record); nothing is written. For each sum-only floor, F60 < F <= F60 + 1e-60 and
    L24 < F <= H24 by Rule E, where H24 = L24 + 1e-24, and each string has its stated decimal places. The box fixtures
    B17 to B24 and the interval fixtures I20 to I31 are exactly the points of these brackets, written as sums with no
    lightest mass. Their expected labels are not read here."""
    fails, floors, lower = [], {}, {}
    sd = gate["derived_expected"]["sum_only_floors_decimal"]
    for ordering in ORDERINGS:
        for kind in ("floor_box3", "floor_central"):
            name = "%s %s" % (ordering, kind)
            edge = sum_only_edge(ordering, kind)
            block = sd[ordering][kind]
            f60, low, high = block["F60"], block["bracket_24_below"], block["bracket_24_above"]
            if not (places_exactly(f60, 60) and places_exactly(low, 24) and places_exactly(high, 24)):
                fails.append("%s: a string does not have 60, 24 and 24 decimal places" % name)
            F60, L, H = dec_fraction(f60), dec_fraction(low), dec_fraction(high)
            sign_F60 = floor_sign(F60, edge)
            sign_up = floor_sign(F60 + SIXTY, edge)
            sign_L = floor_sign(L, edge)
            sign_H = floor_sign(H, edge)
            if sign_F60 != -1 or sign_up < 0:
                fails.append("%s: F60 is not a strict lower bound within 1e-60 (signs %d, %d)"
                             % (name, sign_F60, sign_up))
            if sign_L != -1 or sign_H < 0:
                fails.append("%s: the 24-place bracket is not L24 < F <= H24 (signs %d, %d)"
                             % (name, sign_L, sign_H))
            if H - L != T21_STEP:
                fails.append("%s: H24 - L24 is not 1e-24" % name)
            lower[(ordering, kind)] = L
            floors[name] = {"F60": f60, "bracket_24_below": low, "bracket_24_above": high,
                            "sign_F60": sign_F60, "sign_F60_plus_1e-60": sign_up,
                            "sign_L24": sign_L, "sign_H24": sign_H}

    def point(ordering, kind, k):
        return fixed_decimal(lower[(ordering, kind)] + k * T21_STEP, 24)

    by_box = {fx["id"]: fx for fx in gate["box_fixtures"]}
    by_int = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    box_names, int_names = {}, {}
    for fid, (ordering, kind, k) in T21_BOX.items():
        box_names[fid] = "%s %s %s" % (ordering, kind, POINT_NAME[k])
        fx = by_box.get(fid)
        want = point(ordering, kind, k)
        if fx is None:
            fails.append("%s: missing from box_fixtures" % fid)
        elif (fx.get("ordering"), fx.get("lightest_eV"), fx.get("sum_eV")) != (ordering, None, want):
            fails.append("%s: the gate gives sum_eV %s, the %s is %s" % (fid, fx.get("sum_eV"), box_names[fid], want))
    for iid, (ordering, kind, lo_k, hi_k) in T21_INTERVAL.items():
        lo, hi = point(ordering, kind, lo_k), point(ordering, kind, hi_k)
        int_names[iid] = ["%s %s %s" % (ordering, kind, POINT_NAME[lo_k]),
                          "%s %s %s" % (ordering, kind, POINT_NAME[hi_k])]
        fx = by_int.get(iid)
        if fx is None:
            fails.append("%s: missing from interval_fixtures" % iid)
        elif ((fx.get("kind"), fx.get("ordering"), fx.get("lightest_eV")) != ("interval", ordering, None)
              or (fx.get("sum_lo_eV"), fx.get("sum_hi_eV")) != (lo, hi)):
            fails.append("%s: the gate gives (%s, %s), the bracket points are (%s, %s)"
                         % (iid, fx.get("sum_lo_eV"), fx.get("sum_hi_eV"), lo, hi))
    record = {"reading": T21_READING, "floors": floors, "box_fixtures": box_names, "interval_fixtures": int_names}
    return fails, record


# ---------------------------------------------------------------- T22, the reported values (D78)

RENDERINGS = ("exact", "binary64")
BOX_CORNERS = {"S_min": "min", "S_max": "max"}
T22_READING = ("reported values (T22, D78): each sum-only floor is shown as its certified 60-place truncation, each box "
               "edge of derived_expected.box_edges_decimal as its certified nearest 41-place value, and each threshold as "
               "its exact decimal at 60 places; each shown value equals the gate's report string, and the same values shown "
               "from their binary64 nearest values (M30) do not")


@functools.lru_cache(maxsize=None)
def certified_truncation(x, A, B, places):
    """The lower truncation of F = x + sqrt(A) + sqrt(B) to the given places: lo < F <= lo + 10^-places, by Rule E."""
    with localcontext() as ctx:
        ctx.prec = 120
        approx = _dec(x) + _dec(A).sqrt() + _dec(B).sqrt()
        units = int(approx.scaleb(places).to_integral_value(rounding=ROUND_FLOOR))
    grid = Fraction(1, 10 ** places)
    for k in (0, -1, 1):    # the approximation is far finer than one grid step; neighbours are a margin
        lo = Fraction(units + k, 10 ** places)
        if rule_e(lo, x, A, B) < 0 and rule_e(lo + grid, x, A, B) >= 0:
            return lo
    raise ArithmeticError("no certified %d-place truncation" % places)


@functools.lru_cache(maxsize=None)
def certified_nearest(x, A, B, places):
    """The nearest value to F at the given places, by Rule E against the midpoint of the two grid neighbours of the
    truncation. A midpoint that is exactly F raises ArithmeticError."""
    lo = certified_truncation(x, A, B, places)
    sign = rule_e(lo + Fraction(1, 2 * 10 ** places), x, A, B)    # the sign of (midpoint - F)
    if sign == 0:
        raise ArithmeticError("F is a midpoint at %d places" % places)
    return lo if sign > 0 else lo + Fraction(1, 10 ** places)


def binary64_value(q):
    """The binary64 value nearest to a non-negative rational q, as an exact Fraction: 53 significant bits, ties to even.
    Only the M30 control reads it (D78), to show the reported values as a binary64 literal would."""
    if q == 0:
        return q
    k = 52 - (q.numerator.bit_length() - q.denominator.bit_length())
    while q * Fraction(2) ** k >= 2 ** 53:
        k -= 1
    while q * Fraction(2) ** k < 2 ** 52:
        k += 1
    return Fraction(round(q * Fraction(2) ** k)) / Fraction(2) ** k


def rendered_decimal(q, places, rendering):
    """The decimal the report shows for the exact value q: q itself ("exact"), or the binary64 value nearest to q (M30)."""
    if rendering not in RENDERINGS:
        raise ValueError("unknown rendering %r" % (rendering,))
    if rendering == "binary64":
        q = binary64_value(q)
    return fixed_decimal(q, places)


def check_T22(gate, rendering="exact", th=None):
    """T22 (D78). Returns (failures, record); nothing is written. The report shows each sum-only floor as its certified
    60-place truncation, each box edge of derived_expected.box_edges_decimal as its certified nearest 41-place value, and
    each threshold as its exact decimal at 60 places. Every shown value must equal the gate's report string: the floors in
    thresholds (keys ending _report_F60) and in derived_expected, the box edges in derived_expected, and each threshold at
    60 places. A threshold has no second report string, so its check confirms that the classifier's exact value is shown
    unchanged. rendering "binary64" is M30: the same values from their binary64 nearest values, which must fail."""
    fails, floors, thresholds_shown, boxes = [], {}, {}, {}
    sd = gate["derived_expected"]["sum_only_floors_decimal"]
    for ordering in ORDERINGS:
        for kind in ("floor_box3", "floor_central"):
            name = "%s %s" % (ordering, kind)
            edge = sum_only_edge(ordering, kind)
            shown = rendered_decimal(floor_truncation(edge, 60), 60, rendering)
            in_thresholds = gate["thresholds"][ordering][kind + "_report_F60"]
            in_derived = sd[ordering][kind]["F60"]
            if shown != in_thresholds:
                fails.append("%s: shown %s, thresholds give %s" % (name, shown, in_thresholds))
            if shown != in_derived:
                fails.append("%s: shown %s, derived_expected gives %s" % (name, shown, in_derived))
            floors[name] = shown
    classifier = thresholds(gate) if th is None else th
    for ordering in ORDERINGS:
        for key, value in (("survival_edge", "survival"), ("kill_sum", "kill_sum"), ("kill_lightest", "kill_lightest")):
            text = gate["thresholds"][ordering][key]
            shown = rendered_decimal(classifier[ordering][value], 60, rendering)
            if shown != fixed_decimal(dec_fraction(text), 60):
                fails.append("%s %s: shown %s, the gate gives %s" % (ordering, key, shown, text))
            thresholds_shown["%s %s" % (ordering, key)] = shown
    table = gate["derived_expected"]["box_edges_decimal"]
    for ordering in table:
        for lightest_text, corners in table[ordering].items():
            x = dec_fraction(lightest_text)
            for corner_key, text in corners.items():
                edge = box_edge(ordering, BOX_CORNERS[corner_key], x)
                shown = rendered_decimal(certified_nearest(edge.lightest, edge.A, edge.B, 41), 41, rendering)
                name = "%s %s %s" % (ordering, lightest_text, corner_key)
                if shown != text:
                    fails.append("%s: shown %s, derived_expected gives %s" % (name, shown, text))
                boxes[name] = shown
    record = {"reading": T22_READING, "rendering": rendering, "floors_F60": floors,
              "thresholds_60": thresholds_shown, "box_edges_41": boxes}
    return fails, record


# ---------------------------------------------------------------- T6, the input guards, as a check (D91)

# The inputs that the gate's T6 names, each with the exception type and the message fragment that its guard gives.
T6_INPUTS = (
    ("bool", True, TypeError, "must be a Decimal or a decimal string"),
    ("binary64", 0.06, TypeError, "must be a Decimal or a decimal string"),
    ("NaN", Decimal("NaN"), ValueError, "is not finite"),
    ("+inf", Decimal("Infinity"), ValueError, "is not finite"),
    ("-inf", Decimal("-Infinity"), ValueError, "is not finite"),
    ("non-decimal string", "1/3", ValueError, "is not a decimal string"),
    ("negative", Decimal("-0.06"), ValueError, "is negative"),
)


def t6_battery(th):
    """The T6 battery: (name, call, exception type, message fragment). Each input of T6_INPUTS goes into each entry point
    slot: a point's sum or lightest mass, an interval's sum_lo or sum_hi, and a joint's lightest_lo or lightest_hi. The
    rules that T6 names follow. Each rule raises before any threshold is read, so no threshold mutant reaches it."""
    slots = (
        ("the sum of a point", lambda v: label(v, "NO", None, th)),
        ("the lightest mass of a point", lambda v: label(Fraction(6, 100), "NO", v, th)),
        ("sum_lo of an interval", lambda v: classify_interval("NO", "LCDM", v, Fraction(6, 100), None, th)),
        ("sum_hi of an interval", lambda v: classify_interval("NO", "LCDM", Fraction(5, 100), v, None, th)),
        ("lightest_lo of a joint",
         lambda v: classify_joint("NO", "LCDM", Fraction(5, 100), Fraction(6, 100), v, Fraction(22, 1000), th=th)),
        ("lightest_hi of a joint",
         lambda v: classify_joint("NO", "LCDM", Fraction(5, 100), Fraction(6, 100), Fraction(20, 1000), v, th=th)),
    )
    rows = [("%s as %s" % (kind, slot), functools.partial(call, value), exc, fragment)
            for kind, value, exc, fragment in T6_INPUTS for slot, call in slots]
    rows += [
        ("unknown ordering", lambda: label(Fraction(6, 100), "XX", None, th), ValueError, "ordering must be one of"),
        ("unknown cosmology", lambda: label(Fraction(6, 100), "NO", None, th, cosmology="BAD"), ValueError,
         "cosmology must be one of"),
        ("unknown guard bound",
         lambda: classify_joint("NO", "LCDM", Fraction(6, 100), Fraction(7, 100), Fraction(20, 1000), Fraction(22, 1000),
                                guard_bound="typo"), ValueError, "guard_bound must be one of"),
        ("a sum below 3 x lightest", lambda: label(Fraction(5, 100), "NO", Fraction(2, 100), th), ValueError, "3x guard"),
        ("sum_hi below 3 x lightest_lo",
         lambda: classify_joint("NO", "LCDM", Fraction(5, 100), Fraction(58, 1000), Fraction(2, 100), Fraction(22, 1000),
                                th=th), ValueError, "3x guard on lightest_lo"),
        ("sum_lo above sum_hi", lambda: classify_interval("NO", "LCDM", Fraction(7, 100), Fraction(6, 100), None, th),
         ValueError, "sum_lo above sum_hi"),
    ]
    return rows


def t6_raised(call):
    """The exception that a battery call raises, or None when it returns."""
    try:
        call()
    except Exception as err:   # a guard raises TypeError or ValueError; check_T6 reports any other type
        return err
    return None


def check_T6(gate, th):
    """T6 (D91): each battery input raises the exception type and the message fragment that the gate names, at the entry
    point it is given to. The gate's B16 (a sum below 3 x lightest) and I18 (sum_hi below 3 x lightest_lo) must raise as
    the gate expects. Returns the failures, one for each call that does not raise as named."""
    fails = []
    for name, call, exc, fragment in t6_battery(th):
        err = t6_raised(call)
        if err is None:
            fails.append("%s: no exception, the gate expects %s" % (name, exc.__name__))
        elif type(err) is not exc or fragment not in str(err):
            fails.append("%s: %s %r, the gate expects %s with %r"
                         % (name, type(err).__name__, str(err), exc.__name__, fragment))
    points = {p["id"]: p for p in gate["box_fixtures"]}
    intervals = {fx["id"]: fx for fx in gate["interval_fixtures"]}
    if "B16" not in points or "I18" not in intervals:
        return fails + ["B16 or I18 is missing from the gate"]
    out, reason = point_outcome(points["B16"], th)
    if out != points["B16"]["expect"] or "3x guard" not in (reason or ""):
        fails.append("B16: %s %r, the gate expects %s" % (out, reason, points["B16"]["expect"]))
    out, reason = joint_outcome(intervals["I18"], th=th)
    if out != intervals["I18"]["expect"] or reason != "3x guard on lightest_lo":
        fails.append("I18: %s %r, the gate expects %s" % (out, reason, intervals["I18"]["expect"]))
    return fails


def run_checks(gate28, gate29, mutant=None):
    """All slice-1 checks. Returns (failures by check name, records). mutant is a key of MUTANTS. The M5 switch (IC19,
    D85) and the M6 switch (linear, D86) hold for this run only. The pair is set in a context variable (D88), so a
    nested or overlapping call keeps its own pair, and the previous pair is restored on return even when a check
    raises. A baseline run sets (False, False) itself, so no module pair left by a caller reaches it, and run_checks
    does not write the module pair."""
    kind = None if mutant is None else MUTANTS[mutant][0]
    token = _FLOOR_MODE.set((kind == "ic19", kind == "linear"))
    swap_token = _ORDERING_SWAP.set(kind == "swap")
    de_token = _DE_LCDM.set(kind == "de_lcdm")
    lax_token = _LAX_GUARDS.set(kind == "lax")
    marginal_token = _MARGINAL_CREDIT.set(kind == "marginal")
    nonstrict_token = _NONSTRICT_KILL.set(kind == "nonstrict")
    v21_token = _V21_CONTACT.set(kind == "v21")
    binary64_token = _BINARY64_INPUTS.set(kind == "binary64")
    corner_token = _CORNER_CONSENSUS.set(kind == "corner_joint")
    point_token = _POINT_BOXFREE.set(kind == "point_box")   # M19 (D99): the box step is off for every label call, M19 run only
    interval_token = _INTERVAL_BOXFREE.set(kind == "interval_box")   # M18 (D100): the fixed-lightest box-range checks are off, M18 only
    box64_token = _BINARY64_COMPARE.set(kind == "binary64_box")   # M20 (D106): the box and floor comparisons read binary64, M20 only
    rule2_token = _POINT_RULE2_RAISE.set(kind == "point_raise")   # M21 (D107): point rule 2 raises, M21 run only
    hull_token = _JOINT_HULL_OFF.set(kind == "joint_hull")   # M22 (D108): both joint hull exits are off, M22 run only
    straddle_token = _STRADDLE_INBOX.set(kind == "straddle_inbox")   # M23 (D109): a straddle takes its in-box endpoint, M23 run only
    io_corner_token = _IO_CORNER_SWAP.set(kind == "io_corners")   # M24 (D110): the IO box corners are exchanged, M24 run only
    sum_literal_token = _SUM_LITERAL.set(kind == "sum_literal")   # M25 (D111): the sum-only floors are literals, M25 run only
    decimal_3x_token = _DECIMAL_3X.set(kind == "decimal_3x")   # M26 (D112): the 3x thresholds are Decimal products, M26 run only
    sum_straddle_token = _SUM_STRADDLE_LABEL.set(kind == "sum_straddle")   # M27 (D113): the sum-only floor straddle is labelled, M27 run only
    nonstrict_3x_token = _NONSTRICT_3X.set(kind == "nonstrict_3x")   # M28 (D114): the 3x guards reject equality, M28 run only
    sum_lo_3x_token = _SUM_LO_3X.set(kind == "sum_lo_3x")   # M29 (D115): the interval and joint 3x guards read sum_lo, M29 run only
    step3_token = _STEP3_BOUNDARY_LABEL.set(kind == "step3_boundary")   # M31 (D116): step (iii) returns UNRESOLVED_BOUNDARY_OR_STRADDLE, M31 only
    malformed_token = _MALFORMED_UNRESOLVED.set(kind == "malformed_unresolved")   # M32 (D117): malformed bounds return UNRESOLVED_INTERVAL, M32 only
    joint_guard_token = _JOINT_GUARD_HI.set(kind == "joint_guard_hi")   # M34 (D118): the joint 3x guard reads lightest_hi, M34 only
    f60_token = _F60_DECISION.set(kind == "f60_decision")   # M35 (D119): box_sign compares the decision floors with F60 constants, M35 only
    blanket_token = _BLANKET_SURVIVAL.set(kind == "blanket_survival")   # M36 (D120): label maps the in-box survival branches, M36 only
    upper_token = _UPPER_EDGE_UNTESTED.set(kind == "upper_edge_untested")   # M37 (D121): label skips the above-S_max rejection, M37 only
    outside_token = _OUTSIDE_UNRESOLVED.set(kind == "outside_unresolved")   # M40 (D122): the wholly-outside exits return UNRESOLVED_INTERVAL, M40 only
    raw_straddle_token = _RAW_BOUNDARY_STRADDLE.set(kind == "raw_boundary_straddle")   # M41 (D123): the step (ii) fixed-lightest straddle returns UNRESOLVED_BOUNDARY_OR_STRADDLE, M41 only
    flag_nonstrict_token = _NONSTRICT_FLAGS.set(kind == "flag_nonstrict")   # M14 (D124): strict_flags reads the two named flags at or above their thresholds, M14 only
    try:
        return _run_checks(gate28, gate29, mutant)
    finally:
        _NONSTRICT_FLAGS.reset(flag_nonstrict_token)
        _RAW_BOUNDARY_STRADDLE.reset(raw_straddle_token)
        _OUTSIDE_UNRESOLVED.reset(outside_token)
        _UPPER_EDGE_UNTESTED.reset(upper_token)
        _BLANKET_SURVIVAL.reset(blanket_token)
        _F60_DECISION.reset(f60_token)
        _JOINT_GUARD_HI.reset(joint_guard_token)
        _MALFORMED_UNRESOLVED.reset(malformed_token)
        _STEP3_BOUNDARY_LABEL.reset(step3_token)
        _SUM_LO_3X.reset(sum_lo_3x_token)
        _NONSTRICT_3X.reset(nonstrict_3x_token)
        _SUM_STRADDLE_LABEL.reset(sum_straddle_token)
        _DECIMAL_3X.reset(decimal_3x_token)
        _SUM_LITERAL.reset(sum_literal_token)
        _IO_CORNER_SWAP.reset(io_corner_token)
        _STRADDLE_INBOX.reset(straddle_token)
        _JOINT_HULL_OFF.reset(hull_token)
        _POINT_RULE2_RAISE.reset(rule2_token)
        _BINARY64_COMPARE.reset(box64_token)
        _INTERVAL_BOXFREE.reset(interval_token)
        _POINT_BOXFREE.reset(point_token)
        _CORNER_CONSENSUS.reset(corner_token)
        _BINARY64_INPUTS.reset(binary64_token)
        _V21_CONTACT.reset(v21_token)
        _NONSTRICT_KILL.reset(nonstrict_token)
        _MARGINAL_CREDIT.reset(marginal_token)
        _LAX_GUARDS.reset(lax_token)
        _DE_LCDM.reset(de_token)
        _ORDERING_SWAP.reset(swap_token)
        _FLOOR_MODE.reset(token)


def check_T16(gate, th):
    """T16 (D95), as a check: the numerics at the entry points. Each threshold spelling of the gate is a Decimal or a string
    that reads as an exact rational, and each threshold in use is an exact rational; each gate number of a row, a box
    fixture or a subregion probe is a Decimal or a string that dec_fraction reads exactly. A binary64 sum or lightest mass
    raises TypeError at the label entry point, before any rule runs. The decimal string labels of T16 stay in the unit
    tests, because their labels depend on the thresholds that the mutants move. Returns the list of failures."""
    fails = []
    for o in ORDERINGS:
        for raw_key, key in (("survival_edge", "survival"), ("kill_sum", "kill_sum"), ("kill_lightest", "kill_lightest")):
            if not isinstance(gate["thresholds"][o][raw_key], (Decimal, str)):
                fails.append("threshold %s %s is not a Decimal or a string" % (o, raw_key))
            if not isinstance(th[o][key], Fraction):
                fails.append("threshold %s %s is not an exact rational" % (o, key))
    for p in gate["rows"] + gate["box_fixtures"] + gate["subregion_probes"]:
        for key in ("sum_eV", "lightest_eV"):
            v = p[key]
            if v is None:
                continue
            if not isinstance(v, (Decimal, str)):
                fails.append("%s %s is not a Decimal or a string" % (p["id"], key))
                continue
            try:
                dec_fraction(v)
            except (TypeError, ValueError) as err:
                fails.append("%s %s does not read exactly: %s" % (p["id"], key, err))
    for what, call in (("sum", lambda: label(0.1 + 0.001, "NO", None, th)),
                       ("lightest mass", lambda: label(Fraction(6, 100), "NO", 0.0225, th))):
        try:
            out = call()
        except TypeError:
            continue
        except Exception as err:   # any other exception is not the TypeError that the gate names
            fails.append("a binary64 %s raises %s, not TypeError" % (what, type(err).__name__))
            continue
        fails.append("a binary64 %s is accepted and reads %s, not TypeError" % (what, out))
    return fails


def _run_checks(gate28, gate29, mutant=None):
    """The checks that run_checks wraps; the M5 and M6 switches are set by run_checks, not here."""
    refs = list(gate29["boundary_references"])
    closed_for = {}
    central_closed = False
    compare_ends = True
    clip = False
    kill_sum_at_survival = False
    survival_at_kill = False
    lightest_off = False
    kill_value = None
    flag_override = None
    rendering = "exact"
    if mutant is not None:
        kind, target = MUTANTS[mutant]
        if kind == "drop":
            refs = [r for r in refs if r["id"] != target]
        elif kind == "open":
            for name in (target if isinstance(target, tuple) else (target,)):
                closed_for[name] = False
        elif kind == "centre":
            central_closed = True    # M42: a sum equal to a central floor is MARGINAL_OSC
        elif kind == "kill":
            kill_sum_at_survival = True   # M1 (D81): the kill sum is the survival edge, with no buffer
        elif kind == "survival":
            survival_at_kill = True       # M2 (D82): the survival edge is the kill sum, with no buffer
        elif kind == "lightest":
            lightest_off = True           # M3 (D83): the lightest-mass kill and contact predicates are dropped
        elif kind == "kill_value":
            kill_value = dec_fraction(target)   # M4 (D84): the kill sum of both orderings is the 0.0642 eV bound
        elif kind == "ic19":
            pass                                # M5 (D85): central_edge reads the IC19 switch, which run_checks sets (D88)
        elif kind == "flag":
            flag_override = {M7_FLAG: dec_fraction(target)}   # M7 (D87): only check_T14 reads the moved threshold
        elif kind == "linear":
            pass                                # M6 (D86): the floor readers read the linear switch, which run_checks sets (D88)
        elif kind == "swap":
            pass                                # M8 (D89): the fixture entry points read the swap, which run_checks sets
        elif kind == "de_lcdm":
            pass                                # M9 (D90): the fixture entry points read the DE switch, which run_checks sets
        elif kind == "lax":
            pass                                # M10 (D91): checked_input reads the lax switch, which run_checks sets
        elif kind == "marginal":
            pass                                # M11 (D92): label reads the marginal switch, which run_checks sets
        elif kind == "nonstrict":
            pass                                # M12 (D93): label reads the non-strict switch, which run_checks sets
        elif kind == "v21":
            pass                                # M15 (D94): label reads the v2.1 contact switch, which run_checks sets
        elif kind == "binary64":
            pass                                # M16 (D95): checked_input reads the binary64 switch, which run_checks sets
        elif kind == "corner_joint":
            pass                                # M17 (D98): classify_joint reads the corner switch, which run_checks sets
        elif kind == "interval_box":
            pass                                # M18 (D100): classify_interval reads the interval switch, which run_checks sets
        elif kind == "point_box":
            pass                                # M19 (D99): label reads the point-box switch, which run_checks sets
        elif kind == "binary64_box":
            pass                                # M20 (D106): label, classify_interval and classify_joint read the box switch
        elif kind == "point_raise":
            pass                                # M21 (D107): label reads the point rule 2 switch, which run_checks sets
        elif kind == "joint_hull":
            pass                                # M22 (D108): classify_joint reads the hull switch, which run_checks sets
        elif kind == "straddle_inbox":
            pass                                # M23 (D109): classify_interval reads the straddle switch, which run_checks sets
        elif kind == "io_corners":
            pass                                # M24 (D110): box_edge reads the IO corner switch, which run_checks sets
        elif kind == "sum_literal":
            pass                                # M25 (D111): floor_sign and floor_enclosure read the literal switch, which run_checks sets
        elif kind == "decimal_3x":
            pass                                # M26 (D112): three_x reads the decimal switch, which run_checks sets
        elif kind == "sum_straddle":
            pass                                # M27 (D113): classify_interval reads the straddle label switch, which run_checks sets
        elif kind == "nonstrict_3x":
            pass                                # M28 (D114): three_x_rejects reads the non-strict switch, which run_checks sets
        elif kind == "sum_lo_3x":
            pass                     # M29 (D115): classify_interval and classify_joint read the sum_lo switch, which run_checks sets
        elif kind == "step3_boundary":
            pass                     # M31 (D116): classify_interval's step (iii) reads the boundary label switch, which run_checks sets
        elif kind == "malformed_unresolved":
            pass                     # M32 (D117): classify_interval and classify_joint read the malformed switch, which run_checks sets
        elif kind == "joint_guard_hi":
            pass                     # M34 (D118): classify_joint's 3x guard reads the joint guard switch, which run_checks sets
        elif kind == "f60_decision":
            pass                     # M35 (D119): box_sign reads the F60 switch, which run_checks sets
        elif kind == "blanket_survival":
            pass                     # M36 (D120): label reads the blanket survival switch, which run_checks sets
        elif kind == "upper_edge_untested":
            pass                     # M37 (D121): label reads the upper-edge switch, which run_checks sets
        elif kind == "outside_unresolved":
            pass                     # M40 (D122): classify_interval and classify_joint read the outside-exit switch, which run_checks sets
        elif kind == "raw_boundary_straddle":
            pass                     # M41 (D123): classify_interval reads the straddle label switch, which run_checks sets
        elif kind == "flag_nonstrict":
            pass                     # M14 (D124): strict_flags reads the flag switch, which run_checks sets
        elif kind == "interval":
            compare_ends = False     # M13: step (iii) returns the label at sum_lo without comparing the endpoints
        elif kind == "clip":
            clip = True              # M33: each fixed-lightest straddle is clipped before classification
        else:
            rendering = "binary64"    # M30: only the rendering that T22 reads changes
    th = thresholds(gate29)
    if kill_sum_at_survival:
        th = {o: dict(t, kill_sum=t["survival"]) for o, t in th.items()}
    if survival_at_kill:
        th = {o: dict(t, survival=t["kill_sum"]) for o, t in th.items()}
    if lightest_off:
        th = {o: dict(t, lightest_kill=False, lightest_contact=False) for o, t in th.items()}
    if kill_value is not None:
        th = {o: dict(t, kill_sum=kill_value) for o, t in th.items()}
    refs_by_id = {r["id"]: r for r in refs}
    fails = {}
    fails["constants"] = check_constants_in_gate(gate29)
    fails["rule_b"] = check_rule_b(refs)
    fails["T31"] = check_T31(refs_by_id, gate29)
    fails["T31_partition"], partition_record = check_T31_partition(gate28, th)
    handoff = handoff_object(gate28, gate29)
    fails["T31_handoff"] = check_T31_handoff(handoff, gate28, gate29)
    edge_fails, edge_records = check_edges(gate28, gate29, refs, th, closed_for, central_closed)
    fails["T32"], fails["T33"] = edge_fails["T32"], edge_fails["T33"]
    fails["points"], n_points = check_points(gate29, th)
    fails["rows"] = check_rows(gate29, th)
    fails["T6"] = check_T6(gate29, th)
    fails["T16"] = check_T16(gate29, th)
    fails["T34"], fails["T34_gap_claim"], t34_rows = check_T34(gate29, refs)
    fails["pairs"] = check_pairs(gate28, gate29)
    fails["T28"], joint_outcomes = check_T28(gate29, th)
    fails["T17"], interval_outcomes = check_T17(gate29, th, compare_ends)
    fails["T24"], subregion_outcomes = check_T24(gate29, th, clip)
    fails["T23"], t23_record = check_T23(gate29, th)
    fails["T14"], flag_record = check_T14(gate29, flag_override)
    fails["T21"], sum_only_record = check_T21(gate29)
    fails["T22"], reported_record = check_T22(gate29, rendering, th)
    return fails, {"edges": edge_records, "t34_rows": t34_rows, "points": n_points, "refs": len(refs),
                   "joints": joint_outcomes, "intervals": interval_outcomes, "subregions": subregion_outcomes,
                   "t23": t23_record, "partition": partition_record, "handoff": handoff, "flags": flag_record, "sum_only_floors": sum_only_record,
                   "reported": reported_record}


def build_report():
    gate28 = strict_load(GATE28_PATH, PIN28)
    gate29 = strict_load(GATE29_PATH, PIN29)
    base, rec = run_checks(gate28, gate29)
    mutant_results = {}
    partition_results = {}
    handoff_results = {}
    for name in MUTANTS:
        res, _ = run_checks(gate28, gate29, name)
        mutant_results[name] = sorted(k for k in KILL_CHECKS if res[k])
        partition_results[name] = bool(res["T31_partition"])
        handoff_results[name] = bool(res["T31_handoff"])
    by_id = {r["id"]: r for r in rec["edges"]}
    reached = reached_keys(gate29)
    six_ids = [r["id"] for r in gate28["boundary_references"]]
    edges = []
    for e, hit, gap, fid, detail in rec["t34_rows"]:
        item = {"name": e.name, "ordering": e.ordering, "corner": e.corner,
                "lightest_eV": exact_decimal(e.lightest),
                "radicands_with_x2": [exact_decimal(e.A), exact_decimal(e.B)],
                "footprint": hit,
                "reached": e.key() in reached,
                "crossing_intervals": [] if detail is None else detail[0],
                "near_fixtures": [] if detail is None else detail[1],
                "nearest_fixture": fid,
                "nearest_fixture_sum_gap_eV": None if gap is None else fixed_decimal(gap, 12)}
        if e.name in by_id:
            r = by_id[e.name]
            item.update({"tag": r["tag"], "bracket_41_lo_eV": exact_decimal(r["lo"]),
                         "bracket_41_hi_eV": exact_decimal(r["hi"]),
                         "edge_label": r["edge_label"], "in_box_label": r["in_box_label"],
                         "outside_label": r["outside_label"]})
        edges.append(item)
    gaps = [(e, g, f) for e, hit, g, f, _ in rec["t34_rows"] if not hit and g is not None]
    gap_e, gap_v, gap_f = min(gaps, key=lambda t: t[1])
    claims = {"T34_printed_gap_bound": {
        "printed_bound_eV": "1.6305e-4",
        "holds": gap_v >= MIN_GAP,
        "rounded_down_bound_eV": "1.6304e-4",
        "holds_rounded_down": gap_v >= ROUNDED_DOWN_GAP,
        "reading": T34_READING,
        "exact_minimum_gap_eV": fixed_decimal(gap_v, 12),
        "edge": gap_e.name,
        "nearest_fixture": gap_f,
        "non_footprint_edges_with_fixtures": len(gaps)}}
    return {
        "gate": "wave25_E_cosmo_numass_reproduce_slice1",
        "decision": "D124",
        "pins": {"design_gate_v2_8.json": PIN28, "design_gate_v2_9.json": PIN29},
        "checks": {k: ("PASS" if not v else "FAIL") for k, v in base.items()},
        "failures": {k: v for k, v in base.items() if v},
        "counts": {"point_expectations": rec["points"], "references": rec["refs"],
                   "candidate_edges": len(edges),
                   "reached_edges": sum(1 for e in edges if e["reached"]),
                   "non_footprint_reached_edges": sum(1 for e in edges if e["reached"] and not e["footprint"]),
                   "footprint": sorted(e["name"] for e in edges if e["footprint"])},
        "pairs": {**pair_counts(gate29, six_ids), "reading": PAIR_READING},
        "intervals": rec["intervals"],
        "subregions": rec["subregions"],
        "m15": contact_flips(gate29, thresholds(gate29)),
        "flags": rec["flags"],
        "sum_only_floors": rec["sum_only_floors"],
        "reported_values": rec["reported"],
        "joints": rec["joints"],
        "t23": rec["t23"],
        "partition": rec["partition"],
        "handoff": rec["handoff"],
        "mutants": {m: {"kills": mutant_results[m], "expected": KILLED_BY[m],
                        "as_expected": mutant_results[m] == KILLED_BY[m],
                        "T31_partition_fails": partition_results[m],
                        "T31_handoff_fails": handoff_results[m]} for m in MUTANTS},
        "claims": claims,
        "table_coverage": {"reached_masses_not_in_box_edges_decimal": [
            [o, x] for o, x in uncovered_lightests(gate29)]},
        "edges": edges,
        "open_in_slice_1": [],
    }


def canonical(obj):
    return json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True, allow_nan=False) + "\n"


def main():
    report = build_report()
    OUTPUT_PATH.parent.mkdir(exist_ok=True)
    OUTPUT_PATH.write_bytes(canonical(report).encode("ascii"))
    print("checks:", report["checks"])
    print("candidate edges:", report["counts"]["candidate_edges"], "| point expectations:",
          report["counts"]["point_expectations"])
    print("footprint:", report["counts"]["footprint"])
    print("reached edges:", report["counts"]["reached_edges"], "| pairs raw six/nine:",
          report["pairs"]["six"]["raw"], report["pairs"]["nine"]["raw"])
    print("claims:", report["claims"])
    print("table coverage gaps:", report["table_coverage"])
    print("mutants:", {m: v["kills"] for m, v in report["mutants"].items()})
    print("wrote", OUTPUT_PATH)


if __name__ == "__main__":
    main()
