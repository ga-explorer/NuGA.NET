# SymmetryOperators — symmetry-indexed operator theory for vector-valued signals

This folder implements Part III of *Symmetry-Indexed Operator Theory for Vector-Valued Signals* (v4, 20 Dec 2026).
Every type's XML comment names the definition or theorem it implements, so you can start at any class and find
the paper text it comes from, or start at a theorem below and find its code and its test.

## The one idea

> Choose a symmetry group **G**. The operator class is everything real-linear that commutes with G (the
> commutant 𝒜(G)). The transform is the decomposition of the signal space into G's irreducible pieces. The
> transfer object is the operator restricted to each piece. The distance to the class is measured by group
> averaging. (Executive summary; Axiom of §6.)

The code follows that chain: `Signals` → `Symmetry` → `Operators` → `Transforms` → `Polarization` → `Ladder`.
Each namespace depends only on the ones before it.

## How this reads as Algebraic Signal Processing (Püschel–Moura)

| ASP concept | Classical DFT model | Here | Code |
| --- | --- | --- | --- |
| Signal module ℳ, coordinate map Φ | ℂ[x]/(xᵀ − 1) | 𝒮 = L²(ℤ_T; ℝᴺ) (§6) | `Signals.PeriodicVectorSignal`, `Signals.PhasorVector` |
| Shift | multiplication by x | generators of G: time shift, twisted shift, cyclic phase shift, J, K | `Symmetry.ISymmetryGroup.Generators`, `Symmetry.SymmetryGroups` |
| Filter algebra 𝒜 | polynomials in the shift | the commutant 𝒜(G) (Axiom, §6) | `Operators.OperatorClass` |
| Spectrum | one-dimensional pieces | isotypic blocks of type ℝ, ℂ or ℍ (Thm 1) | `Symmetry.CommutantAnalysis`, `Symmetry.IsotypicComponent` |
| Fourier transform | DFT | 2-D DFT for ℤₙ × ℤ_T (Thm 3); Sₙ, Cₙ (Thm 8) | `Transforms.JointDft`, `Transforms.SequenceTransform`, `Transforms.ClarkeTransform` |
| Frequency response | scalars | one mᵢ × mᵢ matrix over 𝔻ᵢ per block per frequency | `Operators.ConvolutionOperator.TransferMatrices`, `.TransferSurface` |
| (new) distance to the model | — | ρ_G by group averaging (Thm 2) | `Operators.EquivariantProjection` |
| (new) geometry inside a block | — | circular components and polarization planes (Thms 6, 10) | `Polarization` |

`SymmetrySignalModel` puts the triple (𝒜, ℳ, Φ) for a chosen G in one object.

## Theorem-to-code map

| Paper | Statement (short) | Code | Test (Appendix A id) |
| --- | --- | --- | --- |
| §6 | signal space, phasor space ℂⁿ ≅ ℝ²ⁿ with J, K | `PeriodicVectorSignal`, `PhasorVector.J/K` | — |
| §6 Axiom | 𝒜(G) = commutant of G | `OperatorClass.Contains` | T1, T3 |
| Thm 1 | End_Γ(V) ≅ ⊕ M_mᵢ(𝔻ᵢ), dim = Σ mᵢ² dim 𝔻ᵢ | `CommutantAnalysis.Basis/Dimension/SchurPrediction`, `FiniteMatrixGroup.CharacterPrediction` | T1 |
| Cor 1.1 | SO(N), N ≥ 3: scalars only | `RotationGroup` | T1 |
| Cor 1.2 | TOPs torus: one complex gain per plane | `TorusGroup` | T1 |
| Cor 1.3 | cyclic ladder 4n, 2n², 2n, n | `SymmetryGroups.CyclicPhaseShift…` | T1 |
| Thm 2 | 𝒫_G = orthogonal projection; ρ_G; nested identity | `EquivariantProjection`, `ComplexStructureSplit` | T2 |
| Prop 3.1 | Zu = Sₙ diag(λ) Sₙᴴ u; the draft route gives Λu | `CirculantOperator.ApplyViaSequences/ApplyViaBalancedSets/DraftRoute` | C2 |
| §3.2 | (1, α, α²) is negative sequence in abc order | `SequenceTransform.Label` | C1 |
| Thm 3 | 𝒜(Γ × shifts) = convolutions with Ĥ(m) ∈ End_Γ; 2-D DFT | `ConvolutionOperator`, `JointDft` | T3 |
| Thm 4 | H² = −P₀; LTI ⇒ commutes with H ⇒ A₋ = 0 | `HilbertTransform` | T4 |
| Cor 4.1 | analytic map is an isometry onto ⊕ ℂⁿ | `AnalyticMap` | T4 |
| Thm 5 | rotating-frame operators couple ω with 2ω₀ − ω | `RotatingFrameOperator`, `SymmetryGroups.TwistedTimeShift` | T5 |
| Thm 6, Cor 6.1 | z = αe₊ + βe₋; Fortescue = Clarke-plane polarization | `PolarizationDecomposition`, `CircularComponent` | T6 |
| Thm 7 | Q_N ∈ SO(2N), Q⁴ = I, McClellan–Parks multiplicities; fractional path | `RealifiedDftRotor` | T7 |
| Thm 8 | sparse Clarke → sequence map, entries {0, ±1, ±1/√2}, P/N transfers | `SparseSequenceRealization` | T8 |
| Thm 9 | Parseval, real pairing, self-conjugate sectors, reciprocity, order four | `SpectralInvariants`, `CirculantOperator.ReciprocityGap` | T3, C3 |
| Thm 10 | sₖ·sₖ = [2k ≡ 0]; sequence components are circles | `Isotropy` | T9 |
| §16, Prop 10.2 | three-step polarized harmonic spectrum; fixed vs adaptive planes | `PolarizedHarmonicSpectrum`, `PlaneMode` | T9 |
| §15 Table 4 | the ladder of operator classes | `Ladder.OperatorLadder` | — |
| §17, Thm 1 | dihedral Dₙ = ⟨P, R⟩: real-type planes, ⊕ M_c(ℝ) blocks, non-commutative class; with J = reciprocal circuits | `Symmetry.DihedralSymmetry`, `SymmetryGroups.Dihedral*`, `OperatorLadder.DihedralRungs` | `DihedralSymmetryTests` |
| §5, D1 | Dalal's rotor convolution is not additive unless h ∥ e₁ | existing `QuadraticSpaces.Signals.VectorSignals.VVConvolve` | D1 |

The tests live in the separate project `NuGA.NET.Tests/SymmetryOperators/` and are named by these ids. Run them
with `dotnet test NuGA.NET.Tests` from the solution folder.

## Conventions

- **Indices** are 0-based everywhere: channels i, samples t, sequences k, harmonics m (negative frequency −m is bin
  T − m). The draft's 1-based bin n + 2 − k becomes n − k.
- **Signals** are flat row-major arrays, index t·N + i. A channel matrix g acts on signals as I_T ⊗ g, a time matrix
  τ as τ ⊗ I_N.
- **Phasor embedding**: z ∈ ℂⁿ ↦ (Re z, Im z) ∈ ℝ²ⁿ; phase plane k is (coordinate k, coordinate k + n); J rotates
  each plane by +90° (J² = −I); K negates the imaginary half.
- **Sequence transform**: α = e^{j2π/n}, sₖ = (α^{ik})ᵢ/√n, q = Sₙᴴu, so bin k carries sₖ. In abc order the positive
  sequence is bin n − 1.
- **DFTs** are unitary (1/√L) except the amplitude phasor x̂(m) = (2/T)Σ x(t)e^{−j2πmt/T} of `AnalyticMap`, for which
  x(t) = Σ Re(x̂(m) e^{j2πmt/T}).
- **Hilbert transform**: multiplier −j·sign(m), zero at DC and (even T) Nyquist; Theorem 4 holds on 𝒮₀.
- **Polarization**: e_± = (p ± jq)/√2; the e₋ circle turns p → q (sense +1), the e₊ circle p → −q (sense −1).
- **Continuous groups** (U(1), SO(N), tori) are described by Lie-algebra generators for the commutant and by a
  closed-form Haar average.

## Dihedral symmetry (§17, a worked non-abelian case)

§17 lists non-abelian channel groups as an open problem. `Symmetry.DihedralSymmetry` works out the first one,
Dₙ = ⟨P, R⟩ with P the cyclic phase shift and R the phase-order reversal (keep a, swap b ↔ c).

| Group, space | Pieces (Theorem 1) | dim 𝒜(G) | Transfer object |
| --- | --- | --- | --- |
| Dₙ on ℝⁿ | zero, (even n) alternating, ⌊(n−1)/2⌋ planes, all real type, m = 1 | ⌊n/2⌋ + 1 | one real gain per piece (symmetric circulants) |
| Dₙ on ℝ²ⁿ (no J) | same pieces, multiplicity 2 | 4(⌊n/2⌋ + 1) | one 2 × 2 real matrix per piece: non-commutative |
| Dₙ × U(1)_J on ℝ²ⁿ | same pieces, complex type, m = 1 | 2(⌊n/2⌋ + 1) | one complex gain per piece: balanced reciprocal circuits |

The reflection anticommutes with the rotation that makes each ℤₙ plane complex type, so each plane becomes real
type. That is why the class with J is the reciprocal circuits (λₖ = λ_{n−k}): Theorem 9(d) follows from symmetry.
`TransferBlocks` and `FromTransferBlocks` write out the isomorphism 𝒜(Dₙ) ≅ ⊕_ρ M_c(ℝ), and the tests check that
it multiplies blocks correctly. The walkthrough is `Walkthroughs/S17_DihedralSymmetry.cs`.

## Not covered (deliberately)

- Check C4 (the draft's 15° in-plane rotation) needs the draft's matrices R₁, R₂, which the v4 paper does not
  reproduce.
- The general LPTV harmonic transfer function beyond Theorem 5's single mirror sideband, and the N-phase Cartan
  eigenblades (§17, open problems).
- A general numerical isotypic decomposition for arbitrary groups; Theorem 1 is checked by commutant dimension, with
  closed-form decompositions for every group in Table 3.
