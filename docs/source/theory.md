# Theory

## Force field

FFiTS uses a harmonic force field similar to the one of MolBar. The energy is a
sum of
bond, angle, dihedral and repulsive terms. Each term has a reference value
$x_0$ and a parameter $c$; the force constant is $k = c^2$, so it can never
become negative:

$$
E = \sum_\text{bonds} c^2 (r - r_0)^2
  + \sum_\text{angles} c^2 (\theta - \theta_0)^2
  + \sum_\text{dihedrals} c^2 \left[ (\cos\varphi - \cos\varphi_0)^2 + (\sin\varphi - \sin\varphi_0)^2 \right]
  + \sum_\text{pairs} 4 c^2 \left( \frac{\sigma}{r} \right)^{12}
$$

The dihedral term is written with $\cos$ and $\sin$ so it is periodic and
smooth at $\pm\pi$. Lengths are in bohr, angles in radians, energies in
Hartree.

### Terms

- **Bonds** are atom pairs with a Wiberg bond order above the threshold
  (0.3 for pairs of two H–Ne atoms, `bo_treshold` otherwise). Hydrogen bonds
  D–H···A (A = N, O, F), detected by distance, angle and atom type, are added
  as an H···A bond and a D–H···A angle.
- **Angles** are formed by two bonds sharing an atom.
- **Dihedrals** are formed by three bonds in a row. With atom priorities
  (`only_proper_dihedrals = false`, the default), one proper dihedral is kept
  per central bond and the others are replaced by improper dihedrals. Dihedrals
  over (near-)linear angles are dropped.
- **Repulsive terms** act between all atom pairs that are not bonded. $\sigma$
  is the van der Waals distance divided by $2^{1/6}$, so that the minimum of
  the full Lennard-Jones potential with this $\sigma$ would lie at the vdW
  distance. Only the repulsive $r^{-12}$ part is used.

### Parameterization

For a structure at a minimum, the reference values are its bond lengths, angles
and dihedrals. The parameters are fitted so that the FF Hessian reproduces the
xtb Hessian. The objective is the sum of squared differences of all Hessian
elements that couple *different* atoms:

$$
L(\mathbf{c}) = \frac{1}{2} \sum_{A \ne B} \sum_{\alpha\beta}
  \left( H^\text{FF}_{A\alpha,B\beta}(\mathbf{c}) - H^\text{xtb}_{A\alpha,B\beta} \right)^2
$$

It is minimized with damped Newton steps (`ff_parameterization_stepsize`) on all
parameters at once until the change in the Hessian RMSD falls below
`ff_parameterization_threshold`. The repulsive parameters are kept fixed at
`ff_parameter_repulsion` unless `ff_parameterization_constant_repulsion = false`.

## TS force field

The TS FF contains every term of the reactant FF and of the product FF. With
the weights $w_R$ = `factor_reactant` and $w_P$ = `factor_product`
($w_R + w_P = 1$):

**Parameters.** The force constants are mixed linearly:

$$
c_\text{TS} = \sqrt{w_R\, c_R^2 + w_P\, c_P^2}
$$

A term that exists only on one side (e.g. a forming or breaking bond) takes the
parameter of that side. With `scale_one_sided_bonds` (always on in reaction path
mode), a bond that exists only on the side with weight $w$ is additionally
multiplied by $\min(1, 2w)$. It then fades out towards the structure in which
it does not exist, and is unchanged for $w \ge 0.5$.

**Reference values.** Bond lengths, angles and repulsive distances are mixed
linearly, $x_\text{TS} = w_R x_R + w_P x_P$. Dihedrals are averaged on the
circle, so that e.g. $+170°$ and $-170°$ give $180°$ and not $0°$.

A term missing on one side needs a reference value for that side:

- **Angles and dihedrals** take the value measured in that structure.
- **Repulsive pairs** take the value of the other side.
- **Bonds** take the distance of the two atoms in the structure where the bond
  is missing, but at most their van der Waals distance. The cap makes the TS
  independent of how far apart separated molecules are placed in the input.

### Forming and breaking bonds to hydrogen

For an X–H bond (X ≠ H) that forms or breaks, the van der Waals cap is long
compared to the bond, which places the transferred H too far from its
partner in the TS. With `hydrogen_covalent_radius = true` (the default), if
the bond is covalent where it exists (WBO above the threshold), the cap of the
missing side uses the covalent radius of hydrogen (0.32 Å) instead of its van der
Waals radius. It never falls below the bonded length. Hydrogen bonds
H···A keep the van der Waals cap.

## TS guess

The TS guess is the minimum of the TS FF, found by an optimization started from
the reactant, the product, or both (see {doc}`run_modes`). The TS FF is
a smooth interpolation between the two minima, not a model of the barrier, so
the TS guess is an approximation of the TS geometry. It has no reliable
energy and is not a saddle point on any electronic-structure surface. It
should be refined with a TS optimization.
