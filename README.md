# The quantum mixmaster universe with two clocks: what holds for every boundary condition

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## First, what this is and what it is not
- **A model.** The mixmaster universe is the homogeneous universe of Bianchi type IX, a three-sphere whose three radii change independently. We also treat type VIII and, in one theorem, the types I, II, VI₀, VII₀. The metric is diagonal, matter is a massless scalar field and perfect fluids, and there are finitely many variables. Nothing here is a statement about our universe.
- **The wall is put in by hand.** Where the classical universe reaches V = 0 (fluid clock) or infinite volume (scalar clock) at a finite clock value, the quantum theory needs a boundary condition, that is, a self-adjoint extension. There are infinitely many independent choices. We do not show that quantum theory brings a wall about. We show what does not depend on the wall.
- **At any finite T a small probability of small volumes is trivial.** The content of result 1 is that the bound holds for all T at once.
- **Nothing is proved about chaos.** "Mixmaster" is the name of the model. It comes from the irregular reflections of the shape near V = 0. The proofs use the three walls that reflect the shape, not the sequence of the reflections.

## The two clocks
A massless scalar field φ, and the variable T of a perfect fluid P = wρ, −1 ≤ w < 1 (dust w = 0, radiation w = 1/3, clock conjugate to the cosmological constant w = −1). V is the volume.

## The results
For **every self-adjoint extension and every state**:

1. **Fluid clock, types VIII and IX, every w < 1, any Λ:** the largest probability of V ≤ ε over all times T tends to 0 for ε → 0. For states in the domain of the Hamiltonian it is at most of the order ε^{1−w}, up to a factor that is smaller than every negative power of ε, with a constant that does not depend on the wall. The power 1 − w cannot be improved, whatever the wall is.
2. **Fluid clock, types VIII and IX, w < 1/2 (dust and radiation included), Λ = 0:** the essential spectrum of the Hamiltonian is the whole real line. So no wall gives discrete energies. The closed isotropic universe with dust does have discrete energies, for every wall. For w = 1/2 every interval of a fixed length contains a point of the essential spectrum.
3. **Scalar clock, type IX, Λ > 0:** the probability of V ≤ ε tends to 1 for φ → +∞ and for φ → −∞, for every ε > 0, and there are no bound states. No quantum state rests in Einstein's static universe, and none stays for ever between the wall at infinite volume and the curvature barrier, as classical universes can. We have no useful estimate of the time it takes; it can be very long for small Λ.
4. **Fluid clock, late times, Λ = 0, positive fluid energy:** the volume tends to infinity in probability at both ends of the clock for type IX if w < −1/3 (also w = −1/3 if p_T > 9), for type VIII if w ≤ −1/3, and for the types I, II, VI₀, VII₀ for every w < 1. For w = −1 a cosmological constant is allowed.

So for the mixmaster universe with a scalar field and a positive cosmological constant the volume tends to zero at both ends with the scalar clock, and to infinity at both ends with the clock conjugate to the cosmological constant, for every wall in both cases. These are two theories with different scalar products, not two descriptions of one state.

## What stays open
Where the volume goes in type IX with dust or radiation as clock; type VIII with w > −1/3 at late times; the nature of the spectrum in result 2 and the case w > 1/2; the time in result 3; any trace of chaos.

## What was known
- **Our own preprints.** [Fast and slow clocks](https://github.com/arhancanli/quantavane-two-clocks) 1.0 has the same question for type I. For VIII and IX it contained result 1 only for w < −1/3 and with a weaker power, and it contained result 3 for every class A type except IX. [Quantum recollapse](https://github.com/arhancanli/quantavane-quantum-recollapse) 1.0 treats type IX with the scalar clock and Λ ≤ 0. [Quantum mixmaster](https://github.com/arhancanli/quantavane-quantum-mixmaster) 1.0 proves that there is only one extension in that case. New here are result 1 for VIII and IX with w ≥ −1/3 (dust and radiation) and the better power, result 2, result 3 for type IX, and result 4 for the types with curvature.
- **Charles Misner** (1969) named the model and started its quantum theory. **Vladimir Belinskii, Isaak Khalatnikov** and **Evgeny Lifshitz** (1970) described the oscillations at the singularity.
- **Hervé Bergeron, Ewa Czuchry, Jean-Pierre Gazeau** and **Przemysław Małkiewicz** (2017) proved that the shape part of the Hamiltonian at a fixed volume has a purely discrete spectrum. Result 2 is about the full Hamiltonian; both statements are true. The mechanism, zero-point energy in a narrow channel, was studied by **Barry Simon** (1983), and we use it too. With **Włodzimierz Piechocki** (2015) they found a bounce of the empty mixmaster universe in another quantisation, which adds a repulsive potential.
- **Steffen Gielen** and **Lucía Menéndez-Pidal** (2020, 2022, 2025) compared clocks for isotropic universes and treated a type I model with two equal directions. **Tomasz Pawłowski** and **Abhay Ashtekar** (2012) treated the flat isotropic universe with Λ > 0 and the scalar clock for all extensions.
- **Claus Kiefer, Nick Kwidzinski** and **Dennis Piontek** (2019) studied criteria on the wave function for the avoidance of singularities in type I.

The search for earlier work was limited (INSPIRE and GitHub, mostly titles and abstracts). We make no claim of priority.

## Program
The proofs are by hand. `programs/checks.py` (Python 3.9 or newer with numpy, less than a minute) tests four formulas of the proofs in floating-point arithmetic and has controls, false statements that it has to reject. The theorems themselves are not tested numerically.

    cd programs
    pip install numpy
    ./run_and_check.sh python3 checks.py

On one threshold: a false version of a commutator identity counts as rejected if it misses by more than 10⁻³. This threshold was lowered from 10⁻² after the second run, because two false versions did not reach it. In the first run some true statements had failed too, because of errors in the numerics, which were repaired. The true identities hold to 10⁻⁸ and 4·10⁻¹², the false versions miss by at least 3.3·10⁻³ and 3.7·10⁻³. So the threshold lies a factor of about 10⁵ above the error of the identities and a factor of more than 3 below the error of the false versions.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. The proofs of results 3 and 4 use lemmas from the first two preprints above, which are not peer reviewed either. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
