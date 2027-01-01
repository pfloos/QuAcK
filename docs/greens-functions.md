# Green's functions and response

For a given orbital reference, QuAcK can compute one-particle poles with Green's-function methods and two-particle excitation energies with response methods. See [method availability](generated/methods.md) before choosing a reference or a self-consistency scheme.

| Family | Approximation or observable | Settings to record |
|---|---|---|
| GF2 and GF3 | One-particle self-energy through second or third order, with additional variants in the drivers | Reference, self-consistency, regularization, linearization, and root-selection procedure |
| GW | Self-energy built from a Green's function and screened interaction | Reference, TDA for screening, regularization, and quasiparticle solver settings |
| T-matrix | Repeated particle–particle or electron–hole scattering | Channel, self-consistency, and screening or pair-space options |
| IP/EA-ADC and vertex corrections | One-particle poles with ADC or diagrammatic self-energies | Dyson or alternate formulation, diagonal approximation, and static self-energy options |
| phRPA and ppRPA | Neutral excitations and pair addition/removal poles, respectively | Channel, spin sector, TDA, and active orbital space |
| BSE | Neutral or charged two-particle response using a parent calculation | Parent self-energy, channel, static or dynamical kernel, and solver |
| Parquet | Coupled two-particle scattering channels and a one-particle self-energy | One- and two-body iteration counts, DIIS, channel TDA switches, and convergence |

## GF2 and GF3

GF2 uses a second-order self-energy. The `G0F2`, `evGF2`, `qsGF2`, and
`scGF2` flags select different levels of self-consistency. The third-order
routes are `G0F3`, `evGF3`, and `psdG0F3`. See the catalogue for driver coverage.

## Single-shot and self-consistent GW

| Input flag | Scheme | Drivers |
|---|---|---|
| `G0W0` | Single-shot GW from the input orbitals and energies | R, U, G |
| `evGW` | Eigenvalue self-consistency with fixed orbitals | R, U, G |
| `qsGW` | Quasiparticle self-consistency with an updated effective Hamiltonian and orbitals | R, U, G |
| `scGW` | Fully self-consistent GW on the imaginary axis | R and a dedicated Bogoliubov branch |
| `osCOT` | One-shot correlated orbital theory based on the GW supermatrix | R |
| `scCOT` | Quasiparticle self-consistent correlated orbital theory | R |
| `STEOM-eB` | Neutral excitation energies from a GW-derived electron–boson Hamiltonian | R |

Enable `RHF` and put the COT methods row above the test row in `input/methods`.

```text
# osCOT scCOT
  F     T
```

The legacy `# COT` flag selects `osCOT`. The shared solver settings and
self-consistency controls in `input/options` are

```text
# COT: Davidson TDA_COT Davidson_threshold maxSCF thresh DIIS root_width SRG flow
       T        F       1.0e-10            64     1.0e-6 5    0.0        F   500.0
```

`osCOT` builds the screening from the RHF orbitals and energies and applies
one Hermitian COT update. `scCOT` starts from RHF and rebuilds the density,
full Hartree–Fock matrix, MO integrals, and screening at each iteration.
The screening and auxiliary denominators use the current COT eigenvalues.
The orbital update diagonalizes the Hermitian COT Hamiltonian in the active
space, with frozen and removed orbitals held fixed. `thresh` is the maximum
absolute element of the Hamiltonian fixed-point residual in the initial
orthonormal RHF orbital basis, in hartree. `DIIS` sets the history length,
and 0 or 1 disables extrapolation. `maxSCF` limits the number of updates.
The optional `root_width` (hartree) favors poles close to each input
quasiparticle energy. It multiplies the orbital weight by
\(1/[1+((\omega-\varepsilon)/\mathrm{root\_width})^2]\) before the usual
one-to-one assignment. The default of 0 uses unweighted orbital character.
A positive width can change the selected poles. `osCOT` always uses
unweighted orbital character.

`SRG = T` enables complementary dynamical SRG damping for both COT
methods. The physical Fock block and auxiliary energies are unchanged.
Each coupling is multiplied by
\(\sqrt{1-\exp[-2t(\varepsilon_p-D_\alpha)^2]}\), using the reference
orbital energies and auxiliary poles. This preserves a Hermitian
supermatrix and reproduces the diagonal SRG-GW self-energy at the
reference energies. The numerator is frozen in frequency and the
off-diagonal residues use the product of the two coupling factors.
`flow` is in inverse squared hartree. Zero flow with SRG enabled
removes the dynamical couplings. Set `SRG = F` for the bare GW supermatrix.

`Davidson = T` uses the current reference orbitals as seeds to follow one
pole per active occupied and virtual orbital without storing the supermatrix.
`Davidson = F` uses dense diagonalization, with a dimension limit of 4000.
`TDA_COT` selects TDA screening for COT independently of GW. Older options
files without the shared COT row default to Davidson and use `TDA_W` for
COT screening. `Davidson_threshold` is the eigenpair residual tolerance in
hartree, defaulting to `1.0e-10`. Older files with a separate `# scCOT:`
row are also accepted.

The `COT total energy` is the RHF energy functional evaluated on the
determinant formed by filling the lowest eigenvectors of the Hermitian COT
active block and keeping the frozen core doubly occupied. QuAcK reports the
kinetic, electron–nuclear, Hartree, exchange, and nuclear-repulsion terms.

COT also reports two full direct-RPA correlation energies for the same active
space. `dRPA@RHF` uses the RHF reference for `osCOT`. The corresponding
`dRPA@scCOT input` uses the reference of the final self-consistent update.
`dRPA@COT` uses
the Hermitian COT orbitals, their eigenvalues, and the integrals transformed
to that orbital basis. `TDA_COT` changes the screening used to construct COT.
Both printed correlation energies use the full direct-RPA equations.

### STEOM-eB neutral excitation energies

Enable `RHF` and set the STEOM-eB flag in `input/methods` alongside the COT row.

```text
# STEOM-eB
  T
```

Select the model, spin manifolds, and solver in `input/options`.

```text
# STEOM-eB: TDA singlet triplet Davidson n_roots threshold model min_QP_weight generator linear_1b order_1b order_2b transform_WN conversion_roots
            F   T       T       F        5       1.0e-8   1     0.0           1         1         1        1        F            0
```

Models `1` (default) and `2` use the preset values below. Model `3` reads the
generator and kernel settings from the six fields after `min_QP_weight`.
The response, spin selection, Davidson settings, and minimum QP weight can
be set independently for every model. The template shows the model `1`
values in the last six fields.
Models 1–4 obtain the four amplitude blocks of \(s=R_QR_P^{-1}\) with the
charged method selected on a separate row.

```text
# STEOM-eB charged: method(1=joint_GW,2=static_SRG-qsGW) flow
                    2                                  500.0
```

Method `1` (default) selects the joint one-shot GW supermatrix. The Davidson
flag and threshold on the COT line control this charged solve. Method `2`
evaluates the SRG-qsGW correlation self-energy on the RHF reference and
diagonalizes the resulting Hermitian matrix in the active orbital space. The
optional `flow` defaults to 500. For a static eigenpair \((\lambda_k,u_k)\),
the auxiliary component \(\mu\) is \((B^Tu_k)_\mu\) times the diagonal SRG
kernel \((1-e^{-2s\Delta_{k\mu}^2})/\Delta_{k\mu}\), with
\(\Delta_{k\mu}=\lambda_k-D_\mu\) and a zero limit at a vanishing gap.
Then \(s_{\mathrm{graph}}=R_QU^T\), where the columns of \(U\) are the
static eigenvectors.
For models 1–3, the static self-energy replaces the common \(Bs\) one-body term. The neutral
Wick and quadratic corrections follow the selected model.

Both charged methods use the screening selected by `TDA_W` and the active
space defined by `nCore` and `nRyd` in `input/molecule`. With method `2`, the
code assigns the static roots to HF orbitals by overlap weighted by the
physical-space weight \(1/(1+\lVert r_{Qk}\rVert^2)\) of the lifted root.
For models 1–5, a positive `min_QP_weight` retains neutral pairs whose two parent orbitals
both meet the cutoff. The standalone COT method flag is optional.

#### Model 4 with a creation-only generator

For the full singlet and triplet response using the joint GW solver, use

~~~text
# STEOM-eB charged: method(1=joint_GW,2=static_SRG-qsGW) flow
                    1 500.0
# STEOM-eB amplitudes: max_iter threshold DIIS feedback
                       100 1.0e-10 8 T
# STEOM-eB: TDA singlet triplet Davidson n_roots threshold model min_QP_weight
            F   T       T       T        10      1.0e-8    4     0.0
~~~

Change the first flag on the last row to T for electronic TDA. The GW
TDA_W setting independently controls screening. For the static SRG-qsGW
form, use 2 500.0 on the charged row. This evaluates the static potential
once on the RHF reference and bypasses the GW supermatrix.

The creation coefficients are \(S^\nu_{ij}=-s_{j\nu,i}\),
\(S^\nu_{ab}=s_{a\nu,b}\), \(S^\nu_{ai}=\tau^\nu_{ai}\), and
\(S^\nu_{ia}=0\). For joint GW, the root assignment uses the total
projection onto each degenerate HF subspace (tolerance \(10^{-8}\) Eh).
Both charged methods supply the scattering blocks and use the same
nonlinear neutral amplitude equation.

The optional amplitudes row gives the maximum Jacobi updates, Frobenius
residual threshold in hartree, DIIS history (0 or 1 switches DIIS off),
and a flag to include charged-sector feedback. The example gives the
defaults. With feedback enabled the projected residual includes
\(-\mathbf S^\nu_{vv}\mathbf g+\mathbf g\mathbf S^\nu_{oo}\), where
\(\mathbf g=\sum_\mu(\mathbf M^\mu_{vv}\boldsymbol\tau^\mu-
\boldsymbol\tau^\mu\mathbf M^\mu_{oo})\). The printed vacuum shift
cancels from excitation energies.

Joint GW uses the one-body correction
\(\sum_\nu(\mathbf M^\nu\mathbf P_v\mathbf S^\nu-
\mathbf S^\nu\mathbf P_o\mathbf M^\nu)\). The static option replaces
this correction with the symmetrized SRG-qsGW self-energy. Both paths
include bare Hartree–exchange and the induced two-body coefficients
\(M^\nu_{pq}S^\nu_{rs}+S^\nu_{pq}M^\nu_{rs}\), summed over modes.
In TDA, Davidson applies this induced kernel to trial vectors directly.
Full response uses the projected blocks defined below. The induced
term enters the doubles-from-reference block B, while C retains the
bare interaction because the occupied–virtual creation block vanishes.

#### STEOM-eB with electronic and bosonic singles (model 6)

Select STEOM-eB in methods. These rows request sixteen states per spin
with Davidson in the charged and neutral problems.

    # COT: Davidson TDA_COT Davidson_threshold maxSCF thresh DIIS root_width SRG flow
    T F 1.e-9 64 1.e-6 5 0 F 500
    # STEOM-eB amplitudes: max_iter threshold DIIS feedback
    100 1.e-10 8 T
    # STEOM-eB: TDA singlet triplet Davidson n_roots threshold model min_QP_weight
    T T T T 16 1.e-8 6 0.500

Use TDA_W = F on the GW row for full dRPA screening. The neutral
excitation problem is forward only for this model, regardless of the
response TDA flag. The final space is electronic singles. The bosonic
singles enter through the reference displacement. There are no pure
two-boson amplitudes.

The electronic singles and mixed electron-hole plus boson amplitudes
both include the singlet CIS interaction. At each update a linear solve
eliminates the boson displacement. Its potential enters both residuals,
the dressed IP and EA blocks and the final one-body operator. The two
charged couplings are generally different. The printed vacuum shift is
relative to the starting electron–boson vacuum.

Model 6 applies `min_QP_weight` to the **charged roots** and keeps all
neutral electronic singles. Omitting the field after `6` selects 0.500.
Existing inputs ending in `6 0.0` still request the unfiltered calculation.
Change the last value to `0.500` to enable the recommended selection.

The COT Davidson controls govern the separate IP and EA solves. The solver
assigns candidates by HF character, checks independence of their primary
components and uses Ritz overlaps after 200 iterations. For each converged
unit-norm right eigenvector, the primary weight is the squared norm in the
one-hole or one-electron space. The table lists all candidates. Only those
at or above the cutoff enter the transformation.

For each sector, form \(C_P\) and \(C_Q\) from the retained columns. A thin
SVD gives the minimum-norm amplitudes \(U=C_Q C_P^+\). They reproduce the
retained charged poles and vanish on the orthogonal complement of the
retained primary projections. If a sector is empty, its amplitudes are zero.
Inspect the retained counts and smallest singular value. Large individual
weights alone do not guarantee independent projections.

Check the signed neutral spectrum for negative or complex roots even with
the forward response. Set `QUACK_STEOM_VECTORS=1` to print real forward
right eigenvectors in occupied-major order with energies in hartree.
The charged method selector and feedback flag do not apply.

#### Model 5 with electronic singles and quasi-boson doubles

Set the seventh field of the STEOM-eB row to 5. This example requests ten
singlets and ten triplets in TDA with Davidson. Set the first flag to F for
the full projected response. The GW option TDA_W independently selects the screening.

    # STEOM-eB amplitudes: max_iter threshold DIIS feedback
    100 1.e-10 8 T
    # STEOM-eB: TDA singlet triplet Davidson n_roots threshold model min_QP_weight
    T T T T 10 1.e-8 5 0.0

Model 5 solves the electronic singles and electron–hole plus one-boson
amplitudes together. The convergence criterion is the norm of the combined
residual in hartree. DIIS histories of 0 or 1 disable extrapolation.
The one-boson residual is reported separately. Its scalar vertex enters the
charged matrices and effective one-body Hamiltonian. No pure bosonic singles
or two-boson amplitudes are optimized.

Separate dressed IP and EA problems determine the hole and particle blocks
of the creation-only generator. The joint GW / static qsGW selector, SRG
flow and model 4 feedback flag have no effect here. Use the Davidson flag
and threshold on the COT row for both charged solves. Dense charged solves
are limited to 4000 configurations per sector. Davidson follows the primary
orbital character of the right eigenvectors, grouped over degenerate HF
orbitals. Diffuse high virtual states can require many iterations. The
reported primary weight is the squared primary norm of the normalized
right eigenvector, not a biorthogonal residue. The minimum weight filter
acts on both parent orbitals after the charged solves.

The neutral kernel uses the singles-transformed vertices and the bare
residual Coulomb interaction. The response Davidson flag is independent
of the charged solver. As in model 4, TDA Davidson applies the induced
interaction directly, while full response uses explicit coupling blocks.

#### Custom generator and kernel

| Field | Values | Model `1` | Model `2` |
|---|---|---:|---:|
| `generator` | `1` basic GW generator, `2` adds same-space transpose partners, `3` adds neutral conversion blocks, `4` adds both | 1 | 2 |
| `linear_1b` | `1` Johannes's Eq. (29), \(gs\), or `2` complete one-body Wick contraction for the chosen generator | 1 | 2 |
| `order_1b` | `1` linear in \(S\), `2` through \(S^2\) in the one-body term | 1 | 2 |
| `order_2b` | `1` linear in \(S\), `2` through \(S^2\) in the two-body term | 1 | 2 |
| `transform_WN` | `F` bare \(W_N\), `T` bare \(W_N\) plus its quadratic correction in the ranks set to order `2` | F | T |
| `conversion_roots` | Positive number of lowest CIS singlets for generators `3` and `4`. Omit or set to `0` for `1` and `2`. | 0 | 0 |

For example, select the combined generator, complete contractions through
\(S^2\), and transformed \(W_N\), targeting five CIS singlets for the
conversion blocks.

```text
T T T T 5 1.0e-8 3 0.0 4 2 2 2 T 5
```

In occupied–virtual order, the generator coefficients for \(b^\dagger\)
and \(b\) are \(A=(u,x;t,p)\) and \(B=(h,\ell;y,v)\), where
\((h,\ell;t,p)\) are the four GW blocks. Choices `2` and `4` give
\(u=-h^T\) and \(v=-p^T\). Choices `3` and `4` determine \(x,y\)
from the leading neutral singles–pure-boson decoupling equations with the
bare CIS singlet matrix, including the bare interaction in the
decoupling equations for either value of `transform_WN`. The target count
is capped at the number of available pairs after the QP weight filter. It is independent of the
neutral Davidson root count. QuAcK reports the smallest coupled
boson–CIS gap and the largest conversion amplitude. A coupled numerical
degeneracy stops the calculation.

For each mode the complete linear term is
\(E(g)E(A)-E(B)E(g)\), where \(E\) denotes a reference-normal-ordered
one-body operator. With \(F\) the diagonal orbital-energy matrix, the quadratic term is
\(-E(B)E([F,A]+\Omega A)\), with the optional correction
\(-E(B)[W_N,E(A)]\). QuAcK projects the selected one- and two-body parts
onto the electronic response. Every setting includes the bare
Hartree–exchange kernel, giving CIS in TDA and TDHF in full response
when the electron–boson vertex vanishes.

#### Neutral TDA and full response

On the STEOM-eB row, `TDA = T` diagonalizes the reference-subtracted
forward singles block \(A\). Select `TDA = F` for the electronic
excitation/de-excitation response around the RHF determinant and boson vacuum.
For real spin-adapted excitation operators \(Q_u^\dagger\), reference
\(|0\rangle\), and the model's zero-boson transformed Hamiltonian \(G\), the
projected equation of motion in this operator basis gives

\[
L=\begin{pmatrix} A & B \\ -C & -A^T\end{pmatrix},\quad
A_{uv}=\langle 0|Q_u G Q_v^\dagger|0\rangle-\delta_{uv}\langle 0|G|0\rangle,
\quad B_{uv}=\langle 0|Q_u Q_v G|0\rangle,\quad
C_{uv}=\langle 0|G Q_u^\dagger Q_v^\dagger|0\rangle .
\]

The two coupling blocks come from opposite directions of the same
transformation and can differ. The full response is an extension of the
forward STEOM projection using the reference double commutator. Both spin
flags apply in either response.

Set the STEOM-eB `Davidson` flag to `T` for the lowest `n_roots` in each
selected manifold. The convergence threshold is the norm of the right
eigenvector residual in hartree. Full Davidson uses the same spatial subspace
for both components and applies the four blocks separately. Dense
diagonalization is the fallback for complex target Ritz values or failed
convergence. For a stable full response QuAcK reports the positive branch.

#### Charged-sector and neutral-sector checks

With a built executable, `python tests/check_steom_response.py` checks the
singlet and triplet roots of the presets and custom settings against independently evaluated
two-orbital double commutators, using dense and Davidson diagonalization.

Run `python tests/check_steom_eb_lift.py` with PySCF, NumPy and SciPy for a
two-orbital Fock-space check on H₂ and HeH⁺. The script constructs all four GW
blocks by projecting the electron–boson commutator and compares the selected
GW poles with the charged spectra of the parent Hamiltonian.

The reference solver fits a normal-ordered exponential with independent boson
creation and annihilation amplitudes multiplying spin-summed electronic
one-body operators and pair excitations/de-excitations. It simultaneously
matches the joint GW wave operator and zeros the selected charged commutator elements.
A separate diagnostic supplies the exact finite-space ground state as the
reference column. Even then the charged constraints admit different projected
singlet matrix elements. The script also tests imposing the forward
singles-to-pure-boson decoupling equation as an additional neutral condition.
These checks use a finite boson space and are independent of the production
quadratic excitation-energy calculation.

## T-matrix

The particle–particle and electron–hole T-matrix families sum repeated scattering
in their respective channels. The catalogue lists the single-shot, eigenvalue
and quasiparticle self-consistent paths, and the upfolded particle–particle path.

## ADC and vertex corrections

QuAcK includes IP/EA-ADC(2), IP/EA-ADC(3), SOSEX, 2SOSEX, and G3W2 variants.
The catalogue lists the ADC representations and identifies generalized
routes limited to the diagonal Dyson implementation.

## Parquet

`evParquet` and `qsParquet` have restricted and generalized paths.
[`GWParquet`](gw-parquet.md) is a single-shot workflow for canonical RHF.

## Experimental Faddeev

[`FTDA` and `FRPA`](faddeev.md) are standalone experimental implementations
for canonical RHF. The guide describes the pair kernels, couplings, and solver options.

## Response options

The screening TDA switch `TDA_W` and the excitation-space TDA switch `TDA` control different problems. Likewise, `phBSE` and `ppBSE` request different channels. Read the corresponding parent-method routine before using a combination for production results. Record the active orbital space and any frozen-core or CVS settings together with the parent-method options.

## Reading spectra

The quasiparticle equation can admit several roots. Save the pole energy and weight together, especially for inner-valence ionization. For an upfolded Hermitian problem, the weight comes from the squared norm in the one-particle block. A Davidson calculation targeting selected roots gives a subset of that spectrum.

## BSE availability

These entries cover the standard real-reference drivers. They indicate active calls, with dynamical corrections listed separately where checked.

| Parent | R | U | G |
|---|---|---|---|
| `G0W0` | ph and pp, both with optional dynamical correction | ph with optional dynamical correction | ph and pp. The ph dynamical call is inactive |
| `evGW`, `qsGW` | ph and pp, both with optional dynamical correction | ph with optional dynamical correction | ph. The ph dynamical call is inactive |
| `G0F2` | ph and pp | — | ph and pp |
| `evGF2` | ph and pp | — | ph |
| `qsGF2` | ph and pp | — | — |
| `G0T0pp` | ph and pp | — | ph and pp |
| `evGTpp`, `qsGTpp` | ph | — | — |

The [Fortran source index](generated/routines.md) links to the parent and response routines. The table covers the listed families and standard references. CAP, complex references, and alternate workflows require their own checks.

The `phBSE2` kernel switch is used inside the restricted GW particle–hole
BSE routines. Set `phBSE` to enter that response path.
