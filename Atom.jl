module Atom

# =============================================================================
# Atom.jl  --  Static, immutable atomic data only.
#
# This file holds measured, tabulated, or explicitly estimated data and the *structural*
# bookkeeping that turns it into a state vector + transition graph.
#
# Nothing here is dynamics: no energies, no Rabi frequencies, no CG weights,
# no Hamiltonians, no collapse operators. Those are functions of this data and
# belong in a separate file (e.g. Drive.jl). The point is that this layer is a
# fast, isbits, function-ready substrate the physics layer operates *on*.
#
# Design notes (why it is shaped this way):
#   * Half-integer angular momenta (J, F, mF, S) are stored as 2x their value in
#     Int8 fields named `two_*`. This is EXACT (no Rational cost, no float drift)
#     and keeps AtomicState / AtomicTransition fully `isbits` -> contiguous,
#     cache-friendly, GPU-uploadable vectors.
#   * The only String lives in AtomicManifold (there are ~a dozen of them).
#     Everything large references things by Int32 id, never by name.
#   * Transitions are two-level: AtomicLine stores the recorded manifold->manifold
#     numbers ONCE; AtomicTransition is a lightweight substate->substate link.
# =============================================================================

export AtomicManifold, AtomicState, AtomicLine, AtomicTransition, AtomData
export build_substates, build_transitions, build_atom, restrict
export j_value, f_value, mf_value, s_value, polarization_symbol, summarize
export YB171, RB87

# -----------------------------------------------------------------------------
# Types
# -----------------------------------------------------------------------------

"""
    AtomicManifold

A fine-structure manifold (one term symbol, e.g. "(6s6p)3P1"). This is the only
place a human-readable label is stored. All recorded fine-structure data lives
here. `two_*` fields are 2x the physical value.
"""
struct AtomicManifold
    id     :: Int32
    label  :: String     # e.g. "(6s6p)3P1"
    two_s  :: Int8        # 2 * S
    l      :: Int8        # L (always integer: 0=S,1=P,2=D,3=F)
    two_j  :: Int8        # 2 * J
    gJ     :: Float64     # Lande g-factor (recorded)
    A_hfs  :: Float64     # magnetic-dipole hyperfine constant, Hz (recorded; 0 if none)
    B_hfs  :: Float64     # electric-quadrupole hyperfine constant, Hz (recorded; 0 if none,
                          # and identically 0 for I<1 or J<1/2 -- no quadrupole coupling there)
end

"""
    AtomicState

One magnetic substate |manifold, F, mF>. Fully isbits. The fine-structure
quantum numbers (two_s, l, two_j, gJ, A_hfs) are copied in from the manifold so
each state is self-contained in hot loops; `manifold_id` still links back to the
label/manifold for grouping and display.

`energy` is precomputed at construction: the magnetic-dipole hyperfine shift of
this F level relative to its manifold's center of gravity, in Hz (Casimir
formula, A_hfs term only). It is static once built -- downstream code (Zeeman,
light shifts, drive detunings) adds to it rather than recomputing it.
"""
struct AtomicState
    id          :: Int32   # unique 1-based index into the states vector
    manifold_id :: Int32   # owning AtomicManifold.id
    two_s       :: Int8
    l           :: Int8
    two_j       :: Int8
    two_f       :: Int8    # 2 * F
    two_mf      :: Int8    # 2 * mF
    gJ          :: Float64
    A_hfs       :: Float64
    energy      :: Float64 # hyperfine shift vs manifold center, Hz (precomputed)
end

"""
    AtomicLine

A recorded manifold->manifold transition (one spectroscopic line). Stored once;
many substate AtomicTransitions point back to it via `line_id`.
"""
struct AtomicLine
    id              :: Int32
    from_manifold   :: Int32
    to_manifold     :: Int32
    freq            :: Float64   # ANGULAR transition frequency om = 2pic/lambda, rad/s (recorded)
    decay_rate      :: Float64   # Partial Einstein A, s⁻¹ (recorded)
    branching_ratio :: Float64   # recorded
end

"""
    AtomicTransition

A substate->substate edge in the transition graph. Lightweight and isbits: it
only carries connectivity (`from_id`, `to_id`), the recorded-line back-pointer
(`line_id`), and the dipole polarization `q` (-1 sigma-, 0 pi, +1 sigma+), which
is just delta-mF. No coupling strength here -- that is computed downstream.
"""
struct AtomicTransition
    id      :: Int32
    line_id :: Int32
    from_id :: Int32
    to_id   :: Int32
    q       :: Int8    # delta-mF / polarization: -1, 0, +1
end

"""
    AtomData

The whole atom bundled into one immutable object. The Vector fields make this
container itself non-isbits, but that is fine: the container is top-level, while
its *elements* (AtomicState, AtomicTransition) are the isbits things iterated in
hot loops.

`mass_kg` is the atomic (isotope) mass, kg -- atom-wide, not per-state, since mass
does not depend on internal state. It does not enter any operator built in this
file; it is recorded here so `Motion.jl` (Doppler / recoil noise realizations) can
read it off an `AtomData` the same way everything else does, and so it survives
`restrict` unchanged (mass is a property of the atom, not of which substates are
kept).
"""
struct AtomData
    name        :: String
    two_i       :: Int8                    # 2 * nuclear spin I
    mass_kg     :: Float64                 # isotope mass, kg
    manifolds   :: Vector{AtomicManifold}
    states      :: Vector{AtomicState}
    lines       :: Vector{AtomicLine}
    transitions :: Vector{AtomicTransition}
end

# -----------------------------------------------------------------------------
# Convenience readers (inspection only -- not physics)
# -----------------------------------------------------------------------------

j_value(x)  = x.two_j  / 2          # works on AtomicManifold or AtomicState
f_value(s::AtomicState)  = s.two_f  / 2
mf_value(s::AtomicState) = s.two_mf / 2
s_value(x)  = x.two_s  / 2

polarization_symbol(q::Integer) = q == -1 ? :sigma_minus :
                                  q ==  0 ? :pi          :
                                  q ==  1 ? :sigma_plus  : :invalid

"""
    hyperfine_energy(A_hfs, B_hfs, two_j, two_f, two_i) -> Float64

Hyperfine shift of an F level relative to the manifold center of gravity, in Hz,
including both the magnetic-dipole (A) and electric-quadrupole (B) terms (Casimir
formula, Steck Eq. 16):

    E = (A/2) K  +  B * [ (3/2) K(K+1) - 2 I(I+1) J(J+1) ] / [ 2I(2I-1) 2J(2J-1) ]

with K = F(F+1) - I(I+1) - J(J+1). Computed exactly in the `two_*` (=2x) encoding.
Returns 0 when both constants are 0. The B term is skipped (its denominator vanishes)
whenever I < 1 or J < 1 -- physically there is no quadrupole coupling for I=1/2 nuclei
(e.g. Yb-171) or J=1/2 levels, so B is identically 0 there anyway.
"""
function hyperfine_energy(A_hfs::Float64, B_hfs::Float64,
                          two_j::Integer, two_f::Integer, two_i::Integer)
    (A_hfs == 0.0 && B_hfs == 0.0) && return 0.0
    tj = Int(two_j); tf = Int(two_f); ti = Int(two_i)
    # x(x+1) = two_x*(two_x+2)/4  for x stored as two_x = 2x
    K = (tf * (tf + 2) - ti * (ti + 2) - tj * (tj + 2)) / 4
    E = 0.5 * A_hfs * K
    if B_hfs != 0.0 && ti > 1 && tj > 1
        # I(I+1)=ti(ti+2)/4, J(J+1)=tj(tj+2)/4; denom 2I(2I-1)2J(2J-1)=ti(ti-1)tj(tj-1)
        num = 1.5 * K * (K + 1) - 2 * (ti * (ti + 2) / 4) * (tj * (tj + 2) / 4)
        den = ti * (ti - 1) * tj * (tj - 1)
        E += B_hfs * num / den
    end
    return E
end

# -----------------------------------------------------------------------------
# Structural builders (enumeration + dipole connectivity; no dynamics)
# -----------------------------------------------------------------------------

"""
    build_substates(manifolds, two_i) -> Vector{AtomicState}

Enumerate every |F, mF> substate of every manifold for nuclear spin I (passed as
`two_i` = 2I). Pure angular-momentum bookkeeping:
F runs |J - I| .. J + I, and mF runs -F .. F (both in integer steps, i.e. step 2
in the `two_*` encoding). Assigns contiguous 1-based ids.
"""
function build_substates(manifolds::Vector{AtomicManifold}, two_i::Integer)
    states = AtomicState[]
    sid = Int32(0)
    for m in manifolds
        two_f_lo = abs(Int(m.two_j) - Int(two_i))
        two_f_hi = Int(m.two_j) + Int(two_i)
        for two_f in two_f_lo:2:two_f_hi
            for two_mf in -two_f:2:two_f
                sid += Int32(1)
                e = hyperfine_energy(m.A_hfs, m.B_hfs, m.two_j, two_f, two_i)
                push!(states, AtomicState(sid, m.id,
                    m.two_s, m.l, m.two_j,
                    Int8(two_f), Int8(two_mf),
                    m.gJ, m.A_hfs, e))
            end
        end
    end
    return states
end

"""
    build_transitions(states, lines) -> Vector{AtomicTransition}

For each recorded line, connect substates of the `from` manifold to substates of
the `to` manifold that satisfy the electric-dipole *structure*:
|delta-F| <= 1 (excluding F=0 -> F=0) and delta-mF in {-1, 0, +1}. The resulting
`q = delta-mF` labels the polarization. No strengths/CG -- structure only.
"""
# Parity from the listed configurations, including the odd 6s6p and Rb P levels.
function e1_allowed(lower, upper)
    return isodd(lower.l - upper.l) && abs(lower.two_j - upper.two_j) <= 2 &&
           lower.two_j + upper.two_j >= 2
end

function build_transitions(states::Vector{AtomicState}, lines::Vector{AtomicLine})
    # group substate indices by manifold once
    by_manifold = Dict{Int32, Vector{AtomicState}}()
    for s in states
        push!(get!(by_manifold, s.manifold_id, AtomicState[]), s)
    end

    trans = AtomicTransition[]
    tid = Int32(0)
    for line in lines
        froms = get(by_manifold, line.from_manifold, AtomicState[])
        tos   = get(by_manifold, line.to_manifold,   AtomicState[])
        for sf in froms, st in tos
            e1_allowed(sf, st) || continue
            # delta-F selection: |dF| <= 1, not 0->0
            dtwo_f = Int(st.two_f) - Int(sf.two_f)
            abs(dtwo_f) <= 2 || continue
            (sf.two_f == 0 && st.two_f == 0) && continue
            # delta-mF selection: q in {-1,0,+1}
            dtwo_mf = Int(st.two_mf) - Int(sf.two_mf)
            (dtwo_mf == -2 || dtwo_mf == 0 || dtwo_mf == 2) || continue
            tid += Int32(1)
            push!(trans, AtomicTransition(tid, line.id, sf.id, st.id, Int8(div(dtwo_mf, 2))))
        end
    end
    return trans
end

"""
    build_atom(name, two_i, manifolds, lines; mass_kg) -> AtomData

Assemble a complete atom: expand substates, build the transition graph, bundle.
`mass_kg` is the isotope mass (kg); see `AtomData`.
"""
function build_atom(name::String, two_i::Integer,
                    manifolds::Vector{AtomicManifold}, lines::Vector{AtomicLine};
                    mass_kg::Real)
    states = build_substates(manifolds, two_i)
    transitions = build_transitions(states, lines)
    return AtomData(name, Int8(two_i), Float64(mass_kg), manifolds, states, lines, transitions)
end

"""
    restrict(atom, keep) -> AtomData

Carve out a subspace: keep every substate for which `keep(state)::Bool` is true, then
renumber state ids contiguously (1-based) and rebuild the transition graph / line list /
manifold list over the survivors. Use this to drop far-detuned spectator levels (e.g. an
unaddressed hyperfine level) so a rotating-frame solve is not slowed by GHz oscillations.

    # 1S0(F=1/2) + 3P1(F=3/2) + 3D1(F=3/2) resonant subspace
    sub = restrict(YB171, s -> s.manifold_id==1 ||
                               (s.manifold_id==3 && s.two_f==3) ||
                               (s.manifold_id==6 && s.two_f==3))
"""
function restrict(atom::AtomData, keep)
    kept = [s for s in atom.states if keep(s)]
    idmap = Dict{Int32,Int32}()
    newstates = Vector{AtomicState}(undef, length(kept))
    for (i, s) in enumerate(kept)
        ni = Int32(i)
        idmap[s.id] = ni
        newstates[i] = AtomicState(ni, s.manifold_id, s.two_s, s.l, s.two_j,
                                   s.two_f, s.two_mf, s.gJ, s.A_hfs, s.energy)
    end
    keptman  = Set(s.manifold_id for s in kept)
    newman   = [m for m in atom.manifolds if m.id in keptman]
    newlines = [l for l in atom.lines
                if (l.from_manifold in keptman) && (l.to_manifold in keptman)]
    newtrans = AtomicTransition[]
    for t in atom.transitions
        (haskey(idmap, t.from_id) && haskey(idmap, t.to_id)) || continue
        push!(newtrans, AtomicTransition(Int32(length(newtrans) + 1), t.line_id,
                                         idmap[t.from_id], idmap[t.to_id], t.q))
    end
    return AtomData(atom.name * " (restricted)", atom.two_i, atom.mass_kg,
                    newman, newstates, newlines, newtrans)
end

"""
    summarize(a::AtomData)

Print a quick structural summary -- useful to confirm data read in correctly.
"""
function summarize(a::AtomData)
    println("Atom: $(a.name)  (I = $(a.two_i/2))")
    println("  manifolds:   $(length(a.manifolds))")
    println("  substates:   $(length(a.states))")
    println("  lines:       $(length(a.lines))")
    println("  transitions: $(length(a.transitions))")
    println("  per-manifold substate counts:")
    for m in a.manifolds
        n = count(s -> s.manifold_id == m.id, a.states)
        println("    $(rpad(m.label, 14)) J=$(j_value(m))  -> $n substates")
    end
    return nothing
end



# =============================================================================
# Atom definitions (recorded data -- VERIFY THE PHYSICS NUMBERS YOURSELF)
# =============================================================================
# Quantum-number encoding reminder: two_s = 2S, two_j = 2J.
#   S=0 -> 0,  S=1/2 -> 1,  S=1 -> 2
#   J=0 -> 0,  J=1/2 -> 1,  J=1 -> 2,  J=3/2 -> 3,  J=2 -> 4,  J=3 -> 6
# l: S=0, P=1, D=2, F=3.

# -----------------------------------------------------------------------------
# Ytterbium-171  (I = 1/2  ->  two_i = 1)
# Manifold/line numbers transcribed from the Python reference repo's lib/yb171_data.json
# (MMG_Qubit_Architecture, outside this repo -- see Physics/REFERENCES.md).
# -----------------------------------------------------------------------------
# B_hfs is 0.0 for EVERY Yb-171 manifold: I=1/2 has no nuclear electric-quadrupole moment,
# so the electric-quadrupole constant is identically zero (not missing data).
# 6s6d magnetic A estimates use the measured 173Yb constants from Jin et al.
# (doi:10.1143/JPSJ.60.2896), reproduced in arXiv:physics/9810011 Table 3.
# Scale by A(171Yb)/A(173Yb) for 3P1. Isotope-dependent hyperfine anomalies
# are neglected. The 6s6d gJ entries use pure LS coupling.
const _YB171_HFS_ISOTOPE_SCALE = 3957.833 / -1094.0
const _YB171_MANIFOLDS = AtomicManifold[
    #               id  label          2S  L  2J   gJ        A_hfs (Hz)     B_hfs (Hz)
    AtomicManifold(Int32(1), "(6s6s)1S0", 0, 0, 0,  0.0,        0.0,          0.0),
    AtomicManifold(Int32(2), "(6s6p)3P0", 2, 1, 0,  0.0,        0.0,          0.0),
    AtomicManifold(Int32(3), "(6s6p)3P1", 2, 1, 2,  1.492820,   3957.833e6,    0.0),
    AtomicManifold(Int32(4), "(6s6p)3P2", 2, 1, 4,  1.501,      2682.86e6,    0.0),
    AtomicManifold(Int32(5), "(6s6p)1P1", 0, 1, 2,  1.0,       -214.6313e6,   0.0),
    AtomicManifold(Int32(6), "(6s5d)3D1", 2, 2, 2,  0.499,     -2038.27e6,    0.0),
    AtomicManifold(Int32(7), "(6s5d)3D2", 2, 2, 4,  1.16,       1315.00e6,    0.0),
    AtomicManifold(Int32(8), "(6s5d)3D3", 2, 2, 6,  1.34,       1626.97e6,    0.0),
    AtomicManifold(Int32(9), "(6s7s)3S1", 2, 0, 2,  2.01,       6838.69e6,    0.0),
    AtomicManifold(Int32(10), "(6s6d)3D1", 2, 2, 2, 0.5, 818.7e6*_YB171_HFS_ISOTOPE_SCALE, 0.0),
    AtomicManifold(Int32(11), "(6s6d)3D2", 2, 2, 4, 7/6, -732.5e6*_YB171_HFS_ISOTOPE_SCALE, 0.0),
]

# Fine-structure centers of gravity relative to ¹S₀, in Hz. Use a single
# center per manifold so frequency differences close around all line cycles.
# ³P₀: BIPM; ³P₁: arXiv:2303.08421;
# ¹P₁: doi:10.1103/PhysRevA.72.032506, table I;
# ³D₁: doi:10.1103/PhysRevA.109.039902, corrected F′=3/2 line;
# ³S₁: 649 nm optical-clock-referenced spectroscopy (S2211379723002322).
# ³P₂, ³D₂ and ³D₃ use legacy anchors pending calibrated replacement.
const _YB171_P0 = 518295836590863.632
const _YB171_P1 = 539390405761e3 - 3957.833e6 / 2
const _YB171_P2 = 3.7127614e15 / (2π)
const _YB171_S1 = _YB171_P0 + 461871596.07e6 - 6838.69e6 / 2
const _YB171_CENTERS_HZ = (
    0.0, _YB171_P0, _YB171_P1, _YB171_P2, (751525987.761 + 939.523)*1e6,
    _YB171_P0 + 215869125.43e6 + 2038.27e6 / 2,
    _YB171_P1 + 202657933e6, _YB171_P2 + 166700016e6, _YB171_S1,
    # NIST Yb I term separations, cm⁻¹, anchored to the 171Yb 3P1 centroid.
    # The differential isotope shifts of these upper terms are not included.
    _YB171_P1 + (39808.72 - 17992.007)*29979245800.0,
    _YB171_P1 + (39838.04 - 17992.007)*29979245800.0,
)

# (lower manifold, upper manifold, partial Einstein A in s⁻¹)
const _YB171_CHANNELS = (
    (1, 3, 1.1498229e6),  # 1S0 -> 3P1  (556 nm)
    (1, 5, 1.830103384e8),  # 1S0 -> 1P1  (399 nm)
    (2, 6, 1.9352211e6),  # 3P0 -> 3D1  (1389 nm)
    (3, 6, 1.0681415e6),  # 3P1 -> 3D1
    (3, 7, 1.7592919e6),  # 3P1 -> 3D2
    (4, 8, 1.8535397e6),  # 3P2 -> 3D3
    (3, 9, 2.4843715e7),  # 3P1 -> 3S1
    (4, 9, 2.8519378e7),  # 3P2 -> 3S1
    (2, 9, 2pi * 1.516e6),  # 3P0 -> 3S1  (649 nm)
    (4, 6, 3.1415926535897932e4),  # 3P2 -> 3D1  (2093 nm)
    (4, 7, 2.4504422698000388e5),  # 3P2 -> 3D2  (1984 nm)
    (1, 2, 4.481e-2),  # 1S0 -> 3P0 (578.4 nm)
    (1, 4, 1.120e-1),  # 1S0 -> 3P2 (507.35 nm)
    # Partial A estimated from Tang et al. (doi:10.1088/1361-6455/aac181,
    # Table 4) CI+MBPT reduced dipoles, 1.57 and 2.72 e a₀, using the
    # tabulated fine-structure frequencies and upper degeneracy 2J+1.
    (3, 10, 1.73e7),  # 3P1 -> 6s6d 3D1 (458.364 nm)
    (3, 11, 3.13e7),  # 3P1 -> 6s6d 3D2 (457.749 nm)
    # 3P1 -> 6s6d 3D3 is excluded by the E1 ΔJ rule.
)

# Branches are conditional on the recorded channels. The weak 578 and 507 nm
# entries are retained as spectroscopy metadata and excluded from ordinary E1.
const _YB171_LINES = map(enumerate(_YB171_CHANNELS) |> collect) do (id, (lower, upper, rate))
    total = sum(channel[3] for channel in _YB171_CHANNELS if channel[2] == upper)
    omega = 2π * (_YB171_CENTERS_HZ[upper] - _YB171_CENTERS_HZ[lower])
    AtomicLine(id, lower, upper, omega, rate, rate / total)
end

# Isotope mass: 170.9363302 u (AME2020, Yb-171), u = 1.66053906892e-27 kg (CODATA 2018).
const YB171 = build_atom("Yb-171", 1, _YB171_MANIFOLDS, _YB171_LINES; mass_kg = 2.838465e-25)

# -----------------------------------------------------------------------------
# Rubidium-87  (I = 3/2  ->  two_i = 3)
# D1 / D2 lines. Frequencies stored ANGULAR (om = 2pic/lambda); decay = 2*pi*linewidth.
# -----------------------------------------------------------------------------
const _RB87_MANIFOLDS = AtomicManifold[
    #               id  label      2S  L  2J   gJ          A_hfs (Hz)          B_hfs (Hz)
    # D-line manifolds: all values from Steck, "Rubidium 87 D Line Data" (rev 2.2.3), Tables 5-6.
    # gI = -0.0009951414 (Steck Table 6) is a nuclear g-factor, not stored here; Zeeman.zeeman_matrix
    # takes it as a keyword (default 0). 2*A(5S1/2) = 6834.68261 MHz is the ground clock splitting.
    AtomicManifold(Int32(1), "5S1/2", 1, 0, 1,  2.00233113, 3417.341305452e6,  0.0),
    AtomicManifold(Int32(2), "5P1/2", 1, 1, 1,  0.666,       408.328e6,        0.0),
    AtomicManifold(Int32(3), "5P3/2", 1, 1, 3,  1.3362,       84.7185e6,       12.4965e6),
    # --- Higher low-lying levels. Energies: NIST ASD (Rb I), cm^-1 shown in comments. gJ: Lande
    #     (gL=1, gS=2.0023). Excited-state hyperfine A/B are standard-literature 87Rb values and
    #     should be VERIFIED against primary sources; 0.0 means "not populated" (energy + dipole
    #     structure are still correct). Doublet: 2S=1. 2J: 1/2->1, 3/2->3, 5/2->5.
    AtomicManifold(Int32(4),  "4D3/2", 1, 2, 3,  0.799,        0.0,      0.0),      # 19355.649; HFS unresolved
    AtomicManifold(Int32(5),  "4D5/2", 1, 2, 5,  1.200,      -17.0e6,    0.0),      # 19355.203 (FS inverted, below 4D3/2); A: True(2026)/Liao(1974)
    AtomicManifold(Int32(6),  "6S1/2", 1, 0, 1,  2.00233,    807.66e6,   0.0),      # 20132.510
    AtomicManifold(Int32(7),  "6P1/2", 1, 1, 1,  0.666,      132.56e6,   0.0),      # 23715.081
    AtomicManifold(Int32(8),  "6P3/2", 1, 1, 3,  1.334,       27.70e6,   3.953e6),  # 23792.591
    AtomicManifold(Int32(9),  "5D3/2", 1, 2, 3,  0.799,       14.43e6,   0.0),      # 25700.536
    AtomicManifold(Int32(10), "5D5/2", 1, 2, 5,  1.200,       -7.44e6,   0.0),      # 25703.498
    AtomicManifold(Int32(11), "7S1/2", 1, 0, 1,  2.00233,      0.0,      0.0),      # 26311.437; HFS unresolved
]

const _RB87_LINES = AtomicLine[
    #            id  from to   freq om=2pic/lambda (rad/s)          decay (rad/s)     branching
    # D lines from Steck Tables 3-4: freq = 2pi*omega0, decay = Gamma = 2pi*(natural linewidth).
    AtomicLine(Int32(1), Int32(1), Int32(2), 2pi * 3.771074635e14,    2pi * 5.746e6, 1.000),  # D1: 5S1/2 -> 5P1/2 (794.979 nm)
    AtomicLine(Int32(2), Int32(1), Int32(3), 2pi * 3.842304844685e14, 2pi * 6.065e6, 1.000),  # D2: 5S1/2 -> 5P3/2 (780.241 nm)
    # --- Higher low-lying transitions. freq = 2pi*c*(dwavenumber), with NIST ASD term energies
    #     (cm^-1) and c = 2.99792458e10 cm/s, so the source wavenumbers are visible inline. All are
    #     electric-dipole (dL=+-1, dJ=0,+-1). decay_rate = branching = 0.0: these carry the coherent
    #     structure / correct line frequencies only; spontaneous emission is not yet populated (add
    #     per-channel partial rates + branching from lifetime measurements when needed).
    AtomicLine(Int32(3),  Int32(1), Int32(7),  2pi*2.99792458e10*(23715.081 - 0.0),       0.0, 0.0),  # 5S1/2->6P1/2  421.67 nm
    AtomicLine(Int32(4),  Int32(1), Int32(8),  2pi*2.99792458e10*(23792.591 - 0.0),       0.0, 0.0),  # 5S1/2->6P3/2  420.30 nm
    AtomicLine(Int32(5),  Int32(2), Int32(6),  2pi*2.99792458e10*(20132.510 - 12578.950), 0.0, 0.0),  # 5P1/2->6S1/2  1323.9 nm
    AtomicLine(Int32(6),  Int32(3), Int32(6),  2pi*2.99792458e10*(20132.510 - 12816.545), 0.0, 0.0),  # 5P3/2->6S1/2  1366.9 nm
    AtomicLine(Int32(7),  Int32(2), Int32(4),  2pi*2.99792458e10*(19355.649 - 12578.950), 0.0, 0.0),  # 5P1/2->4D3/2  1475.6 nm
    AtomicLine(Int32(8),  Int32(3), Int32(4),  2pi*2.99792458e10*(19355.649 - 12816.545), 0.0, 0.0),  # 5P3/2->4D3/2  1529.2 nm
    AtomicLine(Int32(9),  Int32(3), Int32(5),  2pi*2.99792458e10*(19355.203 - 12816.545), 0.0, 0.0),  # 5P3/2->4D5/2  1529.3 nm
    AtomicLine(Int32(10), Int32(2), Int32(9),  2pi*2.99792458e10*(25700.536 - 12578.950), 0.0, 0.0),  # 5P1/2->5D3/2  762.1 nm
    AtomicLine(Int32(11), Int32(3), Int32(9),  2pi*2.99792458e10*(25700.536 - 12816.545), 0.0, 0.0),  # 5P3/2->5D3/2  776.2 nm
    AtomicLine(Int32(12), Int32(3), Int32(10), 2pi*2.99792458e10*(25703.498 - 12816.545), 0.0, 0.0),  # 5P3/2->5D5/2  776.0 nm
    AtomicLine(Int32(13), Int32(2), Int32(11), 2pi*2.99792458e10*(26311.437 - 12578.950), 0.0, 0.0),  # 5P1/2->7S1/2  728.2 nm
    AtomicLine(Int32(14), Int32(3), Int32(11), 2pi*2.99792458e10*(26311.437 - 12816.545), 0.0, 0.0),  # 5P3/2->7S1/2  741.0 nm
]

# Isotope mass: 86.9091805 u (AME2020, Rb-87), u = 1.66053906892e-27 kg (CODATA 2018).
const RB87 = build_atom("Rb-87", 3, _RB87_MANIFOLDS, _RB87_LINES; mass_kg = 1.443161e-25)

end # module Atom
