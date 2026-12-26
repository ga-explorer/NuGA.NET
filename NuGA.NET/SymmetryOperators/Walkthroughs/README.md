# Walkthrough: Symmetry-Indexed Operator Theory for Vector-Valued Signals (v5)

This folder is a guided tour of *Symmetry_Indexed_Operator_Theory_v5.pdf* (Part III, §6–16, and the new Part IV,
§18–22) **through the NuGA.NET.SymmetryOperators library**. The section and theorem numbers of v6 are the same. Parts I–III of v5 keep the section numbers of v4; the
only change there is the corrected spin-lift period in Theorem 7 (see §18 below).

For every section you get the idea in one paragraph, the mathematics, the
library calls that compute it (with links to the library source), and the numbers the program actually prints.
Read the PDF, this file and the code side by side.

Every number quoted below comes from running these walkthroughs (.NET 10, fixed random seeds). The full console
output is in [`walkthrough-output.txt`](walkthrough-output.txt). The library's own map from theorems to types is
in [`../README.md`](../README.md).

---

## How to run

`Program.Main` already starts the walkthroughs:

```csharp
NuGA.NET.SymmetryOperators.Walkthroughs.WalkthroughRunner.Run(args);
```

`dotnet run` runs every section (about five seconds). `dotnet run -- 11` runs only §11, and `dotnet run -- 9 12`
runs §9 and §12. To get back to the benchmarks in `Program.cs`, delete the two marked lines at the top of `Main`.

## How the folder is organised

| File | PDF | Library types it walks through |
|---|---|---|
| [`S07_StructureTheorem.cs`](S07_StructureTheorem.cs) | §6–7, Thm 1, Cor 1.1–1.3 | `PhasorVector`, `SymmetryGroups`, `CommutantAnalysis`, `FiniteMatrixGroup`, `RotationGroup` |
| [`S08_EquivariantApproximation.cs`](S08_EquivariantApproximation.cs) | §8, Thm 2, §15 | `EquivariantProjection`, `ComplexStructureSplit`, `OperatorClass`, `OperatorLadder` |
| [`S09_JointSpectralTheorem.cs`](S09_JointSpectralTheorem.cs) | §9, Thm 3, Thm 9a–b | `PeriodicVectorSignal`, `ConvolutionOperator`, `JointDft`, `SpectralInvariants` |
| [`S10_HilbertStructure.cs`](S10_HilbertStructure.cs) | §10, Thm 4, Cor 4.1 | `HilbertTransform`, `AnalyticMap` |
| [`S11_RotatingFrame.cs`](S11_RotatingFrame.cs) | §11, Thm 5 | `RotatingFrameOperator`, `SymmetryGroups.TwistedTimeShift` |
| [`S12_Polarization.cs`](S12_Polarization.cs) | §12, Thm 6, Cor 6.1 | `PolarizationDecomposition`, `CircularComponent`, `Isotropy`, `ClarkeTransform` |
| [`S13_DftRotorAndSparseRealization.cs`](S13_DftRotorAndSparseRealization.cs) | §13, Thms 7–8 | `RealifiedDftRotor`, `SparseSequenceRealization` |
| [`S14_Invariants.cs`](S14_Invariants.cs) | §14, Thm 9, Prop 3.1 | `CirculantOperator`, `SequenceTransform.Label` |
| [`S16_UnifiedFramework.cs`](S16_UnifiedFramework.cs) | §16, Thm 10, Prop 10.2, D1 | `PolarizedHarmonicSpectrum`, `PlaneMode`, and the existing `VectorSignals.VVConvolve` |
| [`S18_CartanStructure.cs`](S18_CartanStructure.cs) | §18, Thm 11, Cor 11.1–11.2, Thm 7 (v5 correction) | `DftCartanStructure`, `SpinLift`, `RealifiedDftRotor` |
| [`S17_DihedralSymmetry.cs`](S17_DihedralSymmetry.cs) | §19.1, Thm 12, Thm 9d (kept its v4 name, which v5 cites) | `DihedralSymmetry`, `OperatorLadder.ClassifyDihedral` |
| [`S19_NonAbelianCases.cs`](S19_NonAbelianCases.cs) | §19.2–19.3, Thm 12(c), Prop 12.1, Thm 13 | `DihedralSymmetry.OnCircuits`, `MultiCircuitSequenceNetwork`, `OperatorLadder.CircuitRungs`, `DualPolarizationSymmetry` |
| [`S20_WindowedSignals.cs`](S20_WindowedSignals.cs) | §20, Thms 14–15 | `ChannelUniformAnalysis`, `InstantaneousPolarization` |
| [`S21_SteeredConvolution.cs`](S21_SteeredConvolution.cs) | §21, Thms 16–18, Prop 18.1 | `SteeredConvolution`, `SteeringFields` |
| [`S22_PassivityAndStability.cs`](S22_PassivityAndStability.cs) | §22, Thms 19–21 | `PassivityAnalysis`, `MemorylessPassivity`, `RotatingFrameOperator.AugmentedBlock`, `BalancedStability` |
| [`WalkthroughRunner.cs`](WalkthroughRunner.cs) | — | the entry point |
| [`Fmt.cs`](Fmt.cs) | — | console layout and seeded random inputs only; no mathematics |

All of the mathematics happens in the library. The walkthroughs only choose inputs, call the library, and print
each identity next to the size of its numerical error.

**Conventions** (the library's): indices are 0-based; signals are flat arrays, index t·N + i; α = e^{j2π/n};
the balanced sets are s_k = (α^{ik})ᵢ/√n and the sequence phasors are q = Sₙᴴu, so bin k carries s_k; a phasor
z ∈ ℂⁿ is stored as (Re z ; Im z) ∈ ℝ²ⁿ, so phase plane k is (μ_k, μ_{k+n}) and multiplication by j is
J = [[0, −I], [I, 0]]; the DFTs are unitary (1/√L); e± = (p ± jq)/√2.

---

## The one idea: symmetry decides everything

The whole paper follows from one axiom (§6):

> Choose a symmetry group G. The operator class is its **commutant**
> 𝒜(G) = { A real-linear : A g = g A for every g ∈ G }.

In the library a symmetry is an [`ISymmetryGroup`](../Symmetry/ISymmetryGroup.cs): its `Generators` (what an
operator must commute with) and its `Average` (the Haar average of Theorem 2). Everything else follows:

| Choose G | ⇒ operator class | ⇒ transform | ⇒ transfer object |
|---|---|---|---|
| `ISymmetryGroup` | `OperatorClass` = commutant 𝒜(G) | split the signals into G's irreducible pieces | the operator restricted to each piece |

This is **Algebraic Signal Processing** (Püschel–Moura) with the shift replaced by a group:

| ASP concept | Classical DFT model | Here | Library |
|---|---|---|---|
| shift | x ↦ x(t − 1) | the generators of G | `ISymmetryGroup.Generators` |
| filter algebra | polynomials in the shift | the commutant 𝒜(G) | `OperatorClass` |
| spectrum | one-dimensional pieces | isotypic pieces of type ℝ, ℂ or ℍ (Thm 1) | `CommutantAnalysis`, `IsotypicComponent` |
| Fourier transform | the DFT | projection onto the pieces | `JointDft`, `SequenceTransform`, `ClarkeTransform` |
| frequency response | one number per frequency | one small matrix per piece and frequency | `ConvolutionOperator.TransferMatrices` |
| *(new)* distance to the class | — | ρ_G(A) by group averaging (Thm 2) | `EquivariantProjection.Rho` |
| *(new)* geometry inside a piece | — | circular components (Thms 6, 10) | `PolarizationDecomposition` |

The ladder of §15 (`OperatorLadder.Table4`) is the list of choices worked through below: SO(N) → scalar
filters; TOPs torus → per-plane complex gains; ℤₙ × U(1)_J → balanced circuits; ℤₙ alone → balanced widely
linear operators; ℤₙ × ℤ_T → the 2-D DFT; ℤₙ × twisted shifts → rotating-frame systems; no channel symmetry →
all multichannel LTI systems, decomposed by polarization.

---

## §6–7 — Symmetry decides the operator class (Theorem 1)

**Idea.** You never have to guess which operators are allowed: solve A g = g A. The size of the answer is fixed
in advance by representation theory.

**Math.** If V = ⊕ᵢ Wᵢ^{mᵢ} with Wᵢ irreducible of type 𝔻ᵢ ∈ {ℝ, ℂ, ℍ}, then
End_Γ(V) ≅ ⊕ᵢ M_{mᵢ}(𝔻ᵢ) and dim_ℝ = Σᵢ mᵢ² · dim_ℝ 𝔻ᵢ. Corollary 1.1: SO(N) on ℝᴺ is irreducible of real type
for N ≥ 3, so only scalars commute with it.

**Library.** [`Symmetry/SymmetryGroups.cs`](../Symmetry/SymmetryGroups.cs) builds every group of Table 3, and
[`Symmetry/CommutantAnalysis.cs`](../Symmetry/CommutantAnalysis.cs) both solves the commutation equations and
gives the Schur prediction from the isotypic pieces:

```csharp
var g = SymmetryGroups.CyclicPhaseShift(n);                       // ℤₙ on ℝ²ⁿ (Montoya–Eid)
var predicted = CommutantAnalysis.SchurPrediction(CommutantAnalysis.CyclicDecomposition(n, copies: 2));
var computed  = CommutantAnalysis.Dimension(g);                    // null space of { A X − X A = 0 }
var character = ((FiniteMatrixGroup)g).CharacterPrediction();      // (1/|G|) Σ_g χ(g)²
```

**Output** (all 27 rows of Table 3 agree; excerpt):

```
    Group, space                     n   Schur  computed  character
    Z_n on R^n (real circulants)     3       3         3          3
    Z_n on R^2n (no J)               3      12        12         12
    U(1)_J on R^2n                   3      18        18          -
    Z_n x U(1)_J on R^2n             3       6         6          -
    Z_n x U(1)_J x <K> on R^2n       3       3         3          3
    SO(N) on R^N                     3       1         1          -
    TOPs torus SO(2)^M on R^2M       3       6         6          -
    Mismatches: 0

--- Where the Schur count comes from: the isotypic pieces of Z_3 on R^6 (no J)
    zero sequence          type Real     irrep dim 1, multiplicity 2  ->  m^2 dim D = 4
    sequence pair (1, 2)   type Complex  irrep dim 2, multiplicity 2  ->  m^2 dim D = 8
    || P_SO(3)(A) - (tr A / 3) I ||  for a random A                          0.0e+00
```

**Read it as:** the cyclic ladder (Cor 1.3) is 4n → 2n² → 2n → n as J and K are added. The Montoya–Eid class
(ℤ₃ alone) has dimension 12; the draft's balanced circuits (ℤ₃ × J) have 6, one complex gain per sequence.
Dalal's fully rotation-invariant class collapses to one number: `RotationGroup.Average` returns (tr A/N)·I.

---

## §8 — Equivariant approximation (Theorem 2) and the ladder (§15)

**Idea.** Real devices are never perfectly symmetric. Average the operator over the group: the result is the
closest symmetric operator, and what is left over measures the asymmetry.

**Math.** 𝒫_G(A) = ∫ g A g⁻¹ dg is the orthogonal projection onto 𝒜(G) in the Frobenius inner product, so
ρ_G(A) = ‖A − 𝒫_G A‖/‖A‖ = min_{B∈𝒜(G)} ‖A − B‖/‖A‖, and for G₁ ⊂ G₂:
‖A − 𝒫₂A‖² = ‖A − 𝒫₁A‖² + ‖𝒫₁A − 𝒫₂A‖². For G = U(1)_J, 𝒫_G(A) = A₊ = (A − JAJ)/2 and ρ_J = ‖[A, J]‖/(2‖A‖).

**Library** ([`Operators/EquivariantProjection.cs`](../Operators/EquivariantProjection.cs),
[`Ladder/OperatorLadder.cs`](../Ladder/OperatorLadder.cs)):

```csharp
var g  = SymmetryGroups.CyclicPhaseShiftWithQuarterTurn(3);        // ProductGroup: Average = 𝒫_ℤ₃ ∘ 𝒫_U(1)
var pa = EquivariantProjection.Project(a, g);
var rho = EquivariantProjection.Rho(a, g);
var nested = EquivariantProjection.Nested(a, SymmetryGroups.CyclicPhaseShift(3), g);
var rungs = OperatorLadder.Classify(a);                            // ρ to every rung of the cyclic ladder
```

**Output** (random 6×6 A):

```
    || P_G(A) - CommutantAnalysis.ProjectOntoBasis(A) ||                     2.0e-15
    < A - P_G(A), B >  for B in A(G)   (residual is orthogonal)              8.1e-16
    rho_G(A)              random A: far from balanced                        0.9653
    rho_G(P_G A + 0.05 A) a slightly unbalanced device                       0.1733
    group average: 0.705189    ComplexStructureSplit.RhoJ: 0.705189
    ||A - P2 A||^2 = 26.5302  =  ||A - P1 A||^2 + ||P1 A - P2 A||^2 = 21.5352 + 4.9951

    rung                                              dim    rho(A)  rho(near)  rho(P_Z3 A)
    ℤₙ × U(1)_J × ⟨K⟩: real circulants                  3    0.9743     0.5273       0.8897
    ℤₙ × U(1)_J: balanced circuits (draft)              6    0.9653     0.1733       0.8486
    ℤₙ: balanced widely linear (Montoya–Eid)           12    0.8697     0.1562       0.0000
    U(1)_J: complex-linear                             18    0.7052     0.1266       0.8486
```

**Read it as:** the nested identity splits the error by layer: 21.5 of 26.5 is "not balanced" and 5.0 is
"balanced but not complex-linear". The ladder table shows the same idea for three operators: 𝒫_ℤ₃(A) sits exactly
on the Montoya–Eid rung (ρ = 0) but is far from the draft's rung, because it keeps a conjugate part.

---

## §9 — Time symmetry: the joint spectral theorem (Theorem 3)

**Idea.** Add time shifts to the phase shift. For periodic n-phase signals the symmetry is ℤₙ × ℤ_T, the class
is "convolutions that are circulant in phase and in time", and the transform is the 2-D DFT.

**Math.** A ∈ 𝒜(Γ × shifts) ⇔ A is a convolution whose multiplier satisfies Ĥ(m) ∈ End_Γ(ℂᴺ) and
Ĥ(−m) = conj Ĥ(m). For Γ = ℤₙ, 𝕋 = ℤ_T: Y(k, m) = H(k, m) X(k, m).

**Library** ([`Operators/ConvolutionOperator.cs`](../Operators/ConvolutionOperator.cs),
[`Transforms/JointDft.cs`](../Transforms/JointDft.cs)):

```csharp
var op = ConvolutionOperator.FromCirculantKernel(kernel);          // y_i(t) = Σ c[(i−j) mod n, s] x_j(t − s)
var g  = SymmetryGroups.ChannelAndTime(SymmetryGroups.CyclicChannelShift(3), 12);
var rho = EquivariantProjection.Rho(op.ToMatrix(), g);             // 0: the operator is in the class
var X = JointDft.Forward(x);  var Y = JointDft.Forward(op.Apply(x));  var H = op.TransferSurface();
```

**Output** (n = 3, T = 12):

```
    rho_G(A) = ||A - P_G(A)|| / ||A||                                        2.1e-16
    max |Y - H X| over the 3 x 12 grid                                       7.8e-15
    max |JointDft.Inverse(H X) - y|                                          4.7e-15
    off-diagonal of S^H H^(m) S at m = 1                                     1.3e-15
    || H^(-m) - conj H^(m) ||   (real kernel)                                2.6e-15
    SpectralInvariants.ParsevalDefect                                        0.0e+00
    SpectralInvariants.RealPairingDefect  |X(-k,-m) - conj X(k,m)|           2.5e-15
```

**Read it as:** at each frequency the transfer object `TransferMatrices()[m]` is a 3×3 circulant, and the sequence
transform diagonalises it; its eigenvalues are the column H(·, m) of the transfer surface. The draft's
single-frequency theory is the slice m = ±1.

---

## §10 — The Hilbert transform is the complex structure (Theorem 4)

**Idea.** At one frequency a time shift is a phasor rotation, so time invariance and complex linearity are the
same thing. On whole signals, the Hilbert transform H plays the role of j.

**Math.** (a) H² = −I on 𝒮₀ (no DC, no Nyquist), and H cos(ωt + θ) = sin(ωt + θ). (b) Every LTI operator commutes
with H, so its conjugate-linear part A₋ = ½(A + HAH) is zero. (c) So A₋ ≠ 0 means time variation. Cor 4.1: the
analytic map is an isometry (up to √(T/2)) onto ⊕_{m=1}^{T/2−1} ℂⁿ.

**Library** ([`Operators/HilbertTransform.cs`](../Operators/HilbertTransform.cs),
[`Transforms/AnalyticMap.cs`](../Transforms/AnalyticMap.cs)):

```csharp
var h  = HilbertTransform.Matrix(24, channels: 1);                 // multiplier −j·sign(m)
var p0 = HilbertTransform.ZeroMeanProjector(24, 1);                // H² = −P₀
var aMinus = HilbertTransform.ConjugatePartOnZeroMean(a, 24, 1);   // ½(P₀AP₀ + HAH)
var phasors = AnalyticMap.Forward(x0);                             // x̂(1), …, x̂(11)
```

**Output** (T = 24):

```
    || H^2 + P0 ||                                                           4.1e-15
    max |H cos(w t + 0.3) - sin(w t + 0.3)|  at harmonic 5                   2.7e-15
    max ||A_minus|| / ||A||  (HilbertTransform.ConjugatePartOnZeroMean)      5.7e-16
    modulator: ||A_minus|| / ||A||   (nonzero => not time-invariant)         0.1429
    real dimension of S0 (n = 3, T = 24): 66     of the direct sum over m = 1..11: 66
    norm ratio  sqrt(T/2) ||(x^(m))_m|| / ||x||   (an isometry up to sqrt(T/2)) 1.0000
    max |AnalyticMap.Inverse(Forward(x)) - x|                                1.2e-15
```

**Read it as:** 50 random time-invariant operators have no conjugate part; a simple amplitude modulator does.
The "direct sum of harmonics" and "tensor product" designs are one space; only the operator class differs.

---

## §11 — Rotating frame and mirror coupling (Theorem 5)

**Idea.** Ask for invariance under time shifts *seen from a frame rotating at ω₀* (a machine's dq frame). The
class now contains widely linear operators, and each frequency couples only to its mirror 2ω₀ − ω.

**Math.** With z = x_α + j x_β and twisted shifts (T_s z)(t) = e^{jω₀s} z(t − s): L commutes with all of them ⇔
in the rotating frame z_dq = e^{−jω₀t} z it is z_dq ↦ a ∗ z_dq + b ∗ conj z_dq. In the stationary frame
Y(ω) = A(ω − ω₀) X(ω) + B(ω − ω₀) conj X(2ω₀ − ω).

**Library** ([`Operators/RotatingFrameOperator.cs`](../Operators/RotatingFrameOperator.cs)):

```csharp
var op = RotatingFrameOperator.FromDqGains(48, baseBin: 6, dGain: 1.0, qGain: 0.6);   // a = 0.8, b = 0.2
var l  = op.ToRealMatrix();                                        // L on (Re z, Im z) ∈ ℝ⁹⁶
var rho = EquivariantProjection.Rho(l, SymmetryGroups.TwistedTimeShift(48, 6));
var (direct, mirror) = op.FrequencyResponse(9);
var rhoJ = ComplexStructureSplit.RhoJ(l, PhasorVector.J(48));
```

**Output:**

```
    max_s ||[L, T_s^w0]|| / ||L||   (twisted shifts)                         2.6e-15
    rho_G(L) for G = SymmetryGroups.TwistedTimeShift(48, 6)                  1.3e-15
    ||[L, T_1]|| / ||L||   (plain shift)          <- not time-invariant      0.34
    output bin  3: gain 0.2000
    output bin  9: gain 0.8000
    rho_J of the whole operator = 0.242536     PairRho(9) = 0.242536     (paper: 0.242536)
```

**Read it as:** a tone at bin 9 leaves at bin 9 (gain a) and at its mirror 2·6 − 9 = 3 (gain b). This is the
home of Montoya–Eid's conjugate part, and ρ_J reproduces their 0.242536. (The plain-shift error uses a different
norm from the PDF's 0.76; what matters is that it is far from zero.)

---

## §12 — Polarization: any vector phasor is two circles (Theorem 6)

**Idea.** Dalal asked how to split a general vector signal into bivector exponentials (circular motions in
planes). Answer: Fourier-transform each channel; each coefficient's ellipse splits uniquely into two
counter-rotating circles in its own plane.

**Math.** z = a + jb, plane P = span{a, b} with oriented orthonormal basis (p, q), e± = (p ± jq)/√2. Then
z = α e₊ + β e₋ with α = ⟨e₊, z⟩, β = ⟨e₋, z⟩, ‖z‖² = |α|² + |β|²; the circles have radii |α|/√2 and |β|/√2; the
ellipse has semi-axes (|α| ± |β|)/√2; Re(w e^{jωt}) is a circle ⇔ w·w = 0 (no conjugation).

**Library** ([`Polarization/PolarizationDecomposition.cs`](../Polarization/PolarizationDecomposition.cs),
[`Polarization/Isotropy.cs`](../Polarization/Isotropy.cs)):

```csharp
var r = PolarizationDecomposition.Decompose(z);                    // the signal's own plane
// r.Plus.Coefficient = α, r.Plus.Radius = |α|/√2, r.Plus.Sense = −1;  r.Minus likewise with β, sense +1
var spread = Isotropy.RadiusSpread(r.Plus.Phasor);                 // 0 for a circle
var f = PolarizationDecomposition.InPlane(u, clarkeRow1, clarkeRow2); // a plane fixed by symmetry (Cor 6.1)
```

**Output:**

```
    alpha  = 1.8426 - 0.6049j   -> circle of radius 1.3713, sense -1
    beta   = 1.2900 - 0.6049j   -> circle of radius 1.0075, sense +1
    ellipse semi-axes: (|alpha| +- |beta|)/sqrt2 = 2.3788, 0.3638;   exact (SVD of [Re z, Im z]) = 2.3788, 0.3638
    N = 8:
      (a) max ||alpha e+ + beta e- - z||                                     2.7e-15
      (b) max radius spread of each component (Isotropy.RadiusSpread)        2.7e-15
      (c) max semi-axis error vs exact singular values                       2.7e-15
    || e+ (Clarke plane) - s_1 ||                                            1.8e-16
    polarization plane is orthogonal to (1,1,1):  max |p.1| + |q.1|          1.1e-14
    Clarke-plane split vs Fortescue components (100 phasors)                 3.0e-15
    Labels (§3.2, SequenceTransform.Label): s_1 is Negative, s_2 is Positive sequence in abc order.
```

**Read it as:** for three-phase phasors with no zero sequence, the polarization plane *is* the Clarke plane and
e± are the balanced sets, so Fortescue's split is Theorem 6 in that plane. The semi-axes are checked against exact
singular values, so the error is at rounding level rather than the PDF's grid-limited 1.5 × 10⁻⁵.

---

## §13 — The DFT rotor and the sparse realization (Theorems 7, 8)

**Idea.** The cross-phase DFT is itself a fixed rotation of ℝ²ᴺ of order 4. After the constant, real Clarke
stage, getting to sequence phasors needs only a very sparse orthogonal map.

**Math.** Thm 7: Q_N = realify(F_N) ∈ SO(2N), Q⁴ = I, eigenvalue multiplicities ⌊N/4⌋+1, ⌊(N+2)/4⌋, ⌊(N+1)/4⌋,
⌊(N−1)/4⌋ for 1, −1, −j, j; the path R(t) = exp(tB_N) is a discrete fractional Fourier transform. The spin lift
has period 8 only for N ≡ 0, 3 (mod 4) and 4 otherwise (corrected in v5; see §18). Thm 8: with
Z = Cₙu, q₀ = Z₀, q_k = (Z_c,k − jZ_s,k)/√2, q_{n−k} = (Z_c,k + jZ_s,k)/√2, q_{n/2} = Z_alt; the real 2n×2n map is
orthogonal, has entries in {0, ±1, ±1/√2} and ≤ 2 nonzeros per row.

**Library** ([`Transforms/RealifiedDftRotor.cs`](../Transforms/RealifiedDftRotor.cs),
[`Transforms/SparseSequenceRealization.cs`](../Transforms/SparseSequenceRealization.cs)). Since v5, `Generator` and
`FractionalPath` use the closed form of Theorem 11 (`DftCartanStructure`) instead of a real-Schur matrix logarithm:

```csharp
var rotor = new RealifiedDftRotor(n);
var m = rotor.EigenvalueMultiplicities();                          // vs DftEigenvalueMultiplicities.Predicted(n)
var half = rotor.FractionalPath(0.5);                              // half * half == rotor.Matrix
var real = new SparseSequenceRealization(n);                       // the theorem's formulas, hard-coded
var check = real.ComplexTransfer - seq.Matrix.ConjugateTranspose() * real.Clarke.Matrix.Transpose().ToComplex();
```

**Output:**

```
      N  ||QtQ-I||    det Q  ||Q^4-I||   mult(1, -1, -j, j)   McClellan-Parks   ||R(1/2)^2 - Q||
      8    6.2e-16   1.0000    2.1e-15   (3, 2, 2, 1)         (3, 2, 2, 1)      1.2e-15
      n      q err  M vs S^H C^T   orth err  nonzeros  max/row  entry magnitudes
      3    6.6e-16       8.0e-16    4.4e-16        10        2  {1, 1/sqrt2}
     12    1.4e-15       1.4e-15    9.9e-16        44        2  {1, 1/sqrt2}

    Clarke pair 1 -> sequence 1: Reversing  weight 0.7071
    Clarke pair 1 -> sequence 2: Preserving weight 0.7071
```

**Read it as:** the hard-coded sparse formulas match the definition q = Sₙᴴu for every n from 3 to 12. Each
conjugate pair of sequences is fed by one Clarke pair through one orientation-reversing (N) and one
orientation-preserving (P) plane transfer of weight 1/√2. For n = 3 that is the draft's five-transfer form, now
proved for every n.

---

## §14 — Invariants, and filtering in the sequence domain (Theorem 9, Prop 3.1)

**Idea.** Symmetrical components only work if you weight the balanced sets by the *sequence* phasors. Equal
positive- and negative-sequence impedances come from reciprocity, not passivity.

**Math.** Prop 3.1: Zu = Sₙ diag(λ) Sₙᴴu = Σ_k λ_k q_k s_k; the draft's route Sₙᴴ Σ_k Z(u_k s_k) = Λu is a
diagonal rescaling of u. Thm 9(c): s₀ and (n even) s_{n/2} are real, the self-conjugate sectors where J is
undefined. Thm 9(d): Z = Zᵀ ⇒ λ_k = λ_{n−k}.

**Library** ([`Operators/CirculantOperator.cs`](../Operators/CirculantOperator.cs)):

```csharp
var z = CirculantOperator.Random(3, rng);
z.ApplyViaSequences(u);      // Sₙ diag(λ) Sₙᴴ u      — correct
z.ApplyViaBalancedSets(u);   // Σ_k Z(q_k s_k)        — correct
z.DraftRoute(u);             // Sₙᴴ Σ_k Z(u_k s_k)    — the draft's error, kept as a counterexample
z.ReciprocityGap();          // max_k |λ_k − λ_{n−k}|
```

**Output:**

```
    ApplyViaSequences     S diag(lambda) S^H u  vs  Zu   (max rel.)          1.1e-15
    ApplyViaBalancedSets  sum_k Z(q_k s_k)      vs  Zu   (max rel.)          9.7e-16
    DraftRoute  S^H sum_k Z(u_k s_k) vs Zu   (median / max relative error)   1.13 / 2.03
    n = 4, k = 2: Alternating ||Im s_k|| = 0.000   conj(s_k) = s_2   <- self-conjugate: J is undefined here
    reciprocal      IsReciprocal = True   ...   ReciprocityGap = 7.9e-17
    non-reciprocal  IsReciprocal = False  ...   ReciprocityGap = 5.8e-01
```

Parseval and real-signal pairing (9a, 9b) are checked in §9, and order four (9e) in §13.

---

## §16 — The unified framework (Theorem 10, Prop 10.2)

**Idea.** One three-step analysis contains all three source works: (1) harmonics, (2) symmetry pieces,
(3) circular components. For cyclic symmetry, step 2 already gives circles: Fortescue's components *are* Dalal's
bivector exponentials, with planes fixed by symmetry instead of by the signal.

**Math.** Thm 10: s_k·s_k = (1/n) Σᵢ α^{2ik} = 1 if 2k ≡ 0 (mod n), else 0. So for k ≠ 0, n/2 the component
Re(q s_k e^{jmω₀t}) is a circle of radius |q|/√2; k and n − k turn in opposite senses in the same plane; the zero
and alternating sequences oscillate on a line. Prop 10.2: with symmetry-fixed planes the analysis is linear; with
each coefficient's own polarization plane it is exact but not additive.

**Library** ([`Polarization/PolarizedHarmonicSpectrum.cs`](../Polarization/PolarizedHarmonicSpectrum.cs)):

```csharp
var spec = PolarizedHarmonicSpectrum.Analyze(x);                   // PlaneMode.SymmetryFixed by default
spec.Energy;                                                       // = x.Energy
spec.Reconstruct();                                                // = x
foreach (var c in spec.Components) { /* c.Harmonic, c.Piece, c.Shape (Circle/Line), c.Circle?.Sense */ }
PolarizedHarmonicSpectrum.Analyze(x, PlaneMode.SignalAdaptive);    // Theorem 6 planes: exact, not additive
```

**Output:**

```
    n = 3..12, every k: mismatches 0;  max |s_k.s_k| when isotropic 1.3e-16;  min when self-conjugate 1.0000
    n = 4, k = 1: circle, radius |q|/sqrt2 = 0.9618   (radius spread 4.4e-16)
    n = 4, k = 2: line through the origin (oscillates, does not rotate), half-length |q| = 1.3601
    n = 4: | ||x||^2 - energy over (harmonic, piece, sense) |                5.7e-14
    n = 4: max |x - Reconstruct()|                                           1.2e-15
      piece k = 1: Circle size 0.1173, sense -1 in the plane of the pair (1, 3)
      piece k = 3: Circle size 0.1260, sense +1 in the plane of the pair (1, 3)
    PlaneMode.SymmetryFixed:  max relative additivity error                  3.8e-16
    PlaneMode.SignalAdaptive: median relative additivity error               0.59
    general h:  median / min relative additivity error                       0.45 / 0.21
    h along e1: max relative additivity error                                3.5e-16
```

**Read it as:** the framework is linear exactly as long as the planes come from the symmetry. Dalal's rotor
convolution, run here through NuGA.NET's own `VectorSignals.VVConvolve`, rotates the impulse response by the
input's own rotor, so with a general h it is input-adaptive and lies outside every class 𝒜(G).

---

## §18 — The N-phase Cartan structure of the DFT rotor (Theorem 11, Corollaries 11.1–11.2)

Run it with `dotnet run -- 18`.

**The idea.** Theorem 7 fixes the eigenvalue multiplicities of the DFT for every N. Theorem 11 writes down the
eigenspaces, the eigenblades and the rotor in Spin(2N) without computing a single eigenvector: everything is a
product of the Hartley matrix H (entries cas(2πkl/N)/√N) and the reversal R.

**The mathematics.** H² = R² = I, HR = RH, F² = R, and F = exp(jK) with K = (π/4)(I + R − 2H). The pair (H, R)
takes the values (1, 1), (−1, 1), (1, −1), (−1, −1) on the eigenspaces of 1, −1, −j, j, so the spectral projectors
are P = ¼(I ± H)(I ± R). The generator of Q_N is B_N = [[0, −K], [K, 0]] = πB₋₁ + (π/2)(Bⱼ − B₋ⱼ), and any branch
gives the fractional path Fᵗ = Σ e^{jtθ}P. The commutant of Q_N has dimension (2m₁)² + (2m₋₁)² + 2(mⱼ + m₋ⱼ)²
(Cor. 11.1). The spin lift S_N has S_N⁴ = (−1)^{mⱼ+m₋ⱼ}, so its period is 8 only when N ≡ 0 or 3 (mod 4)
(Cor. 11.2). v4 had said 8 for every N; v5 corrects Theorem 7.

**The library calls.** [`Transforms/DftCartanStructure.cs`](../Transforms/DftCartanStructure.cs) and
[`Transforms/SpinLift.cs`](../Transforms/SpinLift.cs). `SpinLift` models Spin(2N) on ℂ^(2^N) with Jordan–Wigner
Clifford generators, S = exp(¼ Σ B_ab γ_aγ_b), so S γ_b S⁻¹ = Σ_a Q_ab γ_a.

```csharp
var c = new DftCartanStructure(n);
var k = c.Logarithm;                       // (π/4)(I + R − 2H), exp(jK) = F
var p = c.Projector(DftEigenvalue.MinusJ); // ¼(I + H)(I − R), trace = m₋ⱼ
var b = c.Generator;                       // [[0, −K], [K, 0]], exp(B) = Q_N
var lift = new SpinLift(b);                // lift.Period() == c.SpinLiftPeriod
```

**Output (excerpt):**

```
      N     H^2-I     HR-RH     F^2-R  exp(jK)-F  exp(jK')-F   sum P-I     FP-lP  traces (1,-1,-j,j)  McClellan-Parks
      8   8.2e-16   0.0e+00   7.8e-16    2.6e-15     4.8e-15   1.1e-16   4.3e-16  (3, 2, 2, 1)        (3, 2, 2, 1)
     16   1.2e-15   0.0e+00   1.2e-15    7.2e-15     6.0e-15   2.3e-16   5.9e-16  (5, 4, 4, 3)        (5, 4, 4, 3)
    Corollary 11.1, N = 2..8: formula = null space = 8, 10, 22, 28, 40, 50, 70
      N  S g S^-1 - Q g  scalar part  closed product  period  predicted
      2         3.1e-15      1.3e-16         3.2e-16       4          4
      3         2.9e-15      1.9e-17         1.3e-15       8          8
      4         5.0e-15      8.7e-17         3.6e-15       8          8
      5         1.7e-14      6.3e-17         3.4e-15       4          4
      6         2.2e-14      2.5e-17         9.6e-15       4          4
```

**Read it as:** all fifteen sizes N = 2–16 satisfy every identity of Theorem 11 to rounding. The N = 3
eigenvectors of [4] lie in the ranges of P₁, P₋₁, P₋ⱼ, the closed product of Theorem 11(d) is the spin lift up to
sign, and the periods are 4, 8, 8, 4, 4 for N = 2–6, as Corollary 11.2 predicts.

---

## §19.1 — The dihedral ladder (Theorem 12)

Run it with `dotnet run -- 19` (or `-- 17`, its v4 number).

**The idea.** v4 listed non-abelian channel groups as open (its §17): "Theorem 1 covers them; worked engineering
cases do not yet exist." This walkthrough worked the dihedral case out, and v5 states it as Theorem 12 and quotes
this output as its verification. Take the cyclic phase shift P together with the phase-order reversal R (keep phase a, swap b ↔ c). They
generate the dihedral group Dₙ, with RPR = P⁻¹, so the group is not commutative.

**The mathematics.** Under ℤₙ each rotation plane (sequences k, n−k) is of complex type: P acts on it as a complex
structure, and the equivariant maps are a + bJ. R anticommutes with that structure, so under Dₙ the plane is of
real type. On ℝⁿ the class becomes the symmetric circulants, with dimension ⌊n/2⌋ + 1. On the phasor space without J
(two copies of ℝⁿ) every piece has multiplicity 2, so Theorem 1 gives 𝒜 ≅ ⊕_ρ M₂(ℝ). This is the first filter algebra
in the ladder that is non-commutative, with a 2 × 2 real matrix as the transfer object of each piece. Adding J makes
each block one complex gain, which is the class of balanced reciprocal circuits. So λₖ = λ_{n−k} (Theorem 9(d)) is a
consequence of reversal symmetry.

**The library calls.** `DihedralSymmetry.OnChannels / OnPhasors / OnPhasorsWithQuarterTurn`, `Pieces`,
`Decomposition`, `TransferBlocks` and `FromTransferBlocks`, plus `OperatorLadder.ClassifyDihedral`.

**What the program prints (n = 5).** All 12 dimension rows (n = 3–6) agree three ways (Schur, null space and
character). For example, D₅ on ℝ¹⁰ has dimension 12, compared with 20 for ℤ₅. The plane of sequences (1, 4) is
`Complex` under ℤ₅ and `Real` under D₅. Rebuilding A from its blocks is exact to 1.4e-15, and the blocks multiply
to 3.7e-15, while ‖AB − BA‖ = 10.7. A reciprocal circulant has ρ = 1.9e-16 on both dihedral rungs. A rotating
machine has ρ = 0.79, and the nested identity attributes all of that distance to breaking R. A Dₙ × ℤ_T filter has
H(k, m) = H(n − k, m) to 8.9e-16.

---

## §19.2–19.3 — Multiplicity two and quaternionic type (Proposition 12.1, Theorem 13)

Run it with `dotnet run -- 19` (it runs after the dihedral walkthrough).

**The idea.** Two transposed three-phase circuits on one tower carry D₃ identically on both circuits, so every
piece occurs twice. Theorem 12(c) with c = 2 makes the transfer object a 2 × 2 complex matrix per sequence, coupling
the circuits. Dual-polarization signals (Jones vectors in ℂ² ≅ ℝ⁴) under SU(2) are the quaternionic case.

**The mathematics.** Proposition 12.1: (I₂ ⊗ S₃)ᴴ Z (I₂ ⊗ S₃) is block diagonal by sequence, with
Z(0) = [zs + 2zm] and Z(+) = Z(−) = [zs − zm]. The ladder of two circuits has dimensions 24 (ℤ₃ × U(1)_J,
untransposed), 16 (D₃ × U(1)_J, transposed) and 8 (identical circuits, adding the swap). Theorem 13: the commutant of
SU(2) on ℂ² is ℍ = span{I, i, 𝐣, 𝐤}, with 𝐣(Ex, Ey) = (−Ēy, Ēx); on m modes it is M_m(ℍ). Adding U(1) leaves ℂ. With
time shifts, i is the Hilbert transform, so the 𝐣 and 𝐤 parts of a time-invariant operator vanish.

**The library calls.** [`Symmetry/DihedralSymmetry.cs`](../Symmetry/DihedralSymmetry.cs) (`OnCircuits`,
`DecompositionOnCircuits`), [`Operators/MultiCircuitSequenceNetwork.cs`](../Operators/MultiCircuitSequenceNetwork.cs),
`OperatorLadder.CircuitRungs` and [`Symmetry/DualPolarizationSymmetry.cs`](../Symmetry/DualPolarizationSymmetry.cs).

**Output (excerpt):**

```
    Dₙ × S₂ × U(1)_J: identical transposed circuits (sum/difference modes)   8 (predicted 8)
    Dₙ × U(1)_J: transposed circuits (coupled reciprocal)                    16 (predicted 16)
    ℤₙ × U(1)_J: untransposed balanced circuits                              24 (predicted 24)
    off-sequence coupling in (I2 (x) S3)^H Z (I2 (x) S3)                     8.6e-16
    Z(0) =
      0.22 + 1.46j   0.15 + 0.82j
      0.15 + 0.82j   0.20 + 1.38j
    Z(+) =
      0.07 + 0.47j   -0.00 + 0.01j
      -0.00 + 0.01j   0.05 + 0.45j
    |zero-sequence mutual| / |positive-sequence mutual|                      83.4
    Q8 on R^4 / SU(2) on R^4 / U(2) on R^4 / SU(2) on R^4 (x) R^2             4 / 4 / 2 / 16
    T = 9: dim of the time-invariant SU(2) class (predicted T + 1 = 10)      10
```

**Read it as:** the sequence networks are exactly the values printed in §19.2 of the PDF, and the zero-sequence
mutual coupling is about 80 times the positive-sequence one. That is why ground-fault protection of parallel lines
needs zero-sequence mutual compensation. The time-invariant SU(2) class has two real dimensions per harmonic (one
complex gain), and every element commutes with the Hilbert transform.

---

## §20 — Windowed and nonstationary signals (Theorems 14, 15)

Run it with `dotnet run -- 20`.

**The idea.** A channel symmetry acts on the channel factor and a time–frequency analysis on the time factor, so
they commute exactly (Theorem 14). Symmetrical components of a windowed signal are the windowed symmetrical
components, with no condition at all. The ellipse of Theorem 6 extends to every instant through the analytic
signal, exactly when the Bedrosian condition holds (Theorem 15).

**The library calls.** [`TimeFrequency/ChannelUniformAnalysis.cs`](../TimeFrequency/ChannelUniformAnalysis.cs)
(`Stft`, `Analytic`, `CircularStftFrameBounds`, `PieceEnergies`, `SequenceProjectors`) and
[`TimeFrequency/InstantaneousPolarization.cs`](../TimeFrequency/InstantaneousPolarization.cs) (`AnalyticSignal`,
`At`, `SemiAxes`, `SymmetricalComponents`, `MajorAxisTurns`).

**Output (excerpt):**

```
    max_k |STFT(P_k x) - P_k STFT(x)|   (Hann 512, hop 128)                  4.5e-16
    max_k |A(P_k x) - P_k A(x)|   (analytic map)                             1.6e-15
    max over tiles |sum_k E_k(tile) - E(tile)|                               3.6e-15
    carrier bin 400 (condition holds): analytic signal vs u e^(jwt), relative 3.3e-13
    carrier bin 400 (condition holds): instantaneous semi-axes vs envelope   1.5e-13
    carrier bin 150 (condition violated): analytic signal vs u e^(jwt), relative 3.2e-02
    carrier bin 150 (condition violated): instantaneous semi-axes vs envelope 2.1e-02
    max_t | ||q(t)||^2 - ||z(t)||^2 |   (pointwise Parseval)                 1.8e-14
    instantaneous minor semi-axis: min, max   (predicted (1 - 0.3)/sqrt2 = 0.4950) 0.4950, 0.4950
    major-axis turns over the record   (predicted -10, half the 20-bin separation) -10.000
```

**Read it as:** Step 2 of the framework (the symmetry split) holds for any signal. Step 3 (the ellipse) is exact for
one band-separated component, and two unresolved tones are reported as one ellipse with constant axes whose
orientation precesses at half their frequency difference.

---

## §21 — Steered (rotor) convolutions (Theorems 16–18, Proposition 18.1)

Run it with `dotnet run -- 21`.

**The idea.** Dalal's rotor convolution steers the kernel by the input's own direction:
(T_h x)(t) = Σ |x(τ)| Φ(x̂(τ)) h(t − τ). It is the scalar filter h₁ = ⟨e₁, h⟩ plus a nonlinear part (Theorem 16).
It is linear for every h only with algebra steering in ℂ, ℍ or 𝕆, so only for N = 1, 2, 4, 8 (Theorem 17, Hurwitz).
The Haar average over SO(N) keeps exactly the scalar filter (Theorem 18).

**The library calls.** [`Nonlinear/SteeredConvolution.cs`](../Nonlinear/SteeredConvolution.cs) (`Apply`,
`LinearPart`, `NonlinearPart`, `HaarAverage`, `WienerKernel`) and
[`Nonlinear/SteeringFields.cs`](../Nonlinear/SteeringFields.cs) (`MinimalRotor`, `LeftMultiplication` by
Cayley–Dickson, `RandomRotation`, `StabilizerFactor`).

**Output (excerpt):**

```
    (b) T_h x - (h1 * x + T_hperp x)                                         2.5e-16
    (c) additivity error, general h                                          0.668
    (c) additivity error, h along e1                                         3.1e-16
      N   minimal rotor additivity   algebra steering additivity   L_u in SO(N), L_u 1 = u
      2                    2.5e-16                       2.1e-16                   0.0e+00
      3                      0.431                             -                         -
      4                      0.554                       2.6e-16                   4.4e-16
      8                      0.514                       2.8e-16                   1.8e-15
    M = 100 / 400 / 1600: relative error of the Haar average vs h1 * x       0.2092 / 0.0785 / 0.0552
    max |E[f(x) x^T] - L|   (Monte Carlo, 2e5 samples)                       0.0127
```

**Read it as:** the rotor convolution's linear part is exactly Dalal's scalar class (Cor. 1.1), and its size of
nonlinearity is its equivariance residual. There is no linear rotor convolution in ℝ³.

---

## §22 — Passivity and stability on the ladder (Theorems 19–21)

Run it with `dotnet run -- 22`.

**The idea.** Passivity (⟨x, Ax⟩ ≥ 0) and stability decompose block by block, survive projection onto the class,
and can be certified from the symmetry residual.

**The mathematics.** Theorem 19: λ_min(sym 𝒫_G A) ≥ λ_min(sym A) and ‖𝒫_G A‖ ≤ ‖A‖, and A is strictly passive when
‖A − 𝒫_G A‖ < λ_min(sym 𝒫_G A). For ℤₙ × ℤ_T, passivity is Re H(k, m) ≥ 0 on the grid. Theorem 20: a rotating-frame
operator is passive iff every augmented block [[A(ν), B(ν)], [conj B(−ν), conj A(−ν)]] has PSD Hermitian part; a
passive memoryless dq map has ρ_J ≤ 1/√2. Theorem 21: a balanced loop has one stability test per sequence, and a
normal balanced loop with margin δ stays stable under every perturbation with ‖Δ‖ < δ.

**The library calls.** [`Passivity/PassivityAnalysis.cs`](../Passivity/PassivityAnalysis.cs) (`PassivityAnalysis`,
`PassivityCertificate`, `MemorylessPassivity`, `BalancedStability`) and `RotatingFrameOperator.AugmentedBlock` /
`MinAugmentedHermitianEigenvalue` / `FromMultipliers`.

**Output (excerpt):**

```
    violations: passivity, margin, gain                                      0, 0, 0
    certified, of which non-passive                                          2077, 0
    one conjugate pair of bins at Re H = -0.1: lambda_min(sym A)             -0.100
    random dynamic operator (T = 48): augmented-block min, direct min eigenvalue -2.2627, -2.2627
    dq example of [4] (axis gains 1.0, 0.6): passive, rho_J                  True, 0.2425
    largest rho_J among passive random 2 x 2 maps (bound 1/sqrt2 = 0.7071)   0.7069
    per-sequence eigenvalues mu_k                                            (-0.1000 + 0.0000j, -2.0500 - 1.4722j, -2.0500 + 1.4722j)
    random unbalanced perturbations with ||Delta|| < delta: count, unstable  9936, 0
    beyond the margin: unstable (the bound is not vacuous)                   471
```

**Read it as:** the counts match the PDF's check V5 in kind (its seeds differ: 2 095 certified of 5 000 there,
9 989 inside the margin of 20 000). None of the certified operators is non-passive and none of the perturbations
inside the margin is unstable.

---

## Where the numbers differ from the PDF

All identities hold to rounding (10⁻¹⁴ or better). Values fixed by the theory match the PDF exactly: Table 3,
ρ_J = 0.242536, the McClellan–Parks counts, the sparsity pattern (10 nonzeros at n = 3), the 66 = 66 dimension
count and the mirror gains 0.80 / 0.20. Values that come from random draws differ a little because the seeds
differ: the draft-route error in §14 (median 1.13 here, 1.13 in the PDF), the additivity errors in §16 (0.59 vs
0.40, measured here on whole signals rather than single coefficients; D1 0.45 vs 0.34), and the plain-shift error
in §11 (0.34 here as a relative commutator norm, vs 0.76). In Part IV the same applies to the random checks of
§21 (additivity 0.67 vs 0.63; Haar error 0.055 at M = 1 600 on T = 16 here, 0.035 on T = 32 in the PDF) and §22
(the counts above); the deterministic values (§18 tables, the double-circuit networks, ρ_J = 0.2425, the loop
eigenvalues −0.1 and −2.05 ± 1.4722j, the −10 turns) match the PDF exactly.
