# LAMMPS WCA pair styles

Minimally modified versions of two LAMMPS LJ pair styles to implement the WCA potential.

Mainly an exercise in simplify input syntax for WCA + dipole simulations.

## wca/cut

Usage example:

```
pair_style	wca/cut
pair_coeff	1 1 40.0 1.0 
```

For a WCA potential acting between atom type 1 and atom type 1, with an epsilon parameter of `40`
and a sigma parameter of `1.0`. Cutoff distance is calculated automatically from sigma and so
is not accepted as an input to either `pair_style` or `pair_coeff`. The `pair` and `tail` 
arguments to `pair_modify` will do nothing. The underlying LJ potential is cut at the position of
the LJ minimum and shifted to zero energy at that distance regardless.

Note that the above is functionally identical to the following using unmodified LAMMPS.

```
variable rmin equal 2.0^(1.0/6.0)
pair_style	lj/cut ${rmin} 
pair_modify     shift yes
pair_coeff	1 1 40.0 1.0 ${rmin}
```

This style is provided purely as a means to simplify input files.

## wca/cut/dipole/long

This one was motivated by some ambiguity in the LAMMPS docs at [https://docs.lammps.org/pair_dipole.html](https://docs.lammps.org/pair_dipole.html), 
which states (at the time of writing) "*This pair style does not support the pair_modify shift option for the energy of the Lennard-Jones portion of the pair interaction*".
In hindsight I think that relates only to the `lj/sf/dipole/sf` command, which is only one of four pair styles described on that page.

That would make WCA difficult to implement, requiring one to implement a separate WCA using lj/cut within a hybrid pair style, and setting the epsilon 
parameter of the `lj/cut/dipole/long` to zero.

Turns out that was a misunderstanding and `pair modify shift yes` works fine with the LJ part of `lj/cut/dipole/long` and so WCA can be implemented easily. At least
this modified WCA specific version cuts down on the number of input lines needed.

To use this modified pair style, for example:

```
# Real space cutoff for dipole interaction
variable dpcut equal 6.0

# Specify pair style. Note we don't provide a cutoff the WCA part
# that's computed automatically given sigma.
pair_style wca/cut/dipole/long ${dpcut}
pair_coeff 1 1 40.0 1.0 

# Set the dipole mu for the single atom type
set type 1 dipole 0 0 1.7398654   

# Set a kspace style to handle the long range part of the dipole interaction
kspace_style pppm/dipole 1.0e-4

```
This sets a WCA potential with an epsilon parameter of 40 and a sigma of 1. As above
do not specify a cutoff or shift for the WCA potential. This is handled automatically.
A dipole of magnitude mu=1.7398654 is initialised along the z-axis for each particle.


This should be functionally identical to the following in unmodified LAMMPS:

```
# Position of minimum in LJ potential
variable rmin equal 2.0^(1.0/6.0)

# Real space cutoff for dipole interaction
variable dpcut equal 6.0

pair_style lj/cut/dipole/long ${rmin} ${dpcut}

# Implement WCA
pair_coeff      1 1 40.0 1.0 ${rmin}
pair_modify     shift yes

# Add dipole
set type 1 dipole 0 0 1.7398654

# Set a kspace style to handle the long range part of the dipole interaction
kspace_style pppm/dipole 1.0e-4

```

## Installation

Make sure you have the DIPOLE package installed into LAMMPS. Copy the `pair_wca_cut` files into `lammps/src`
and the `pair_wca_cut_dipole_long` files into `lammps/src/DIPOLE`. 

Then (re)compile LAMMPS as normal.
