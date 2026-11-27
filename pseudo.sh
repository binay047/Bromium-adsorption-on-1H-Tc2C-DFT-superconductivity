#!/bin/bash
# Set a variable pp for 6 PPs.
for pp in C.pbe -hgh.UPF \
C.pz -hgh.UPF \
C.pbe -n-rrkjus_psl .0.1. UPF \
C.pz -n-rrkjus_psl .0.1. UPF \
C.pbe -n-kjpaw_psl .1.0.0. UPF \
C.pz -n-kjpaw_psl .0.1. UPF; do
# Make input file for the vc -relax calculation.
cat > vc -relax.$pp.in << EOF
&CONTROL
  calculation = 'relax'
  etot_conv_thr =   5.0000000000d-06
  forc_conv_thr =   1.0000000000d-05
  outdir = './out/'
  prefix = 'aiida'
  pseudo_dir = './pseudo/'
  tprnfor = .true.
  tstress = .true.
  verbosity = 'high'
/
&SYSTEM
  degauss =   2.0000000000d-02
  ecutrho =  600
  ecutwfc =  60
  ibrav = 0
  nat = 5
  nosym = .false.
  nspin = 2
  ntyp = 3
  occupations = 'smearing'
  smearing = 'cold'
  assume_isolated = '2D'
  starting_magnetization(1) =   1.0000000000d-01
  starting_magnetization(2) =   1.0000000000d-01
  starting_magnetization(3) =   3.3333333333d-01
/
&ELECTRONS
  conv_thr =   1.0000000000d-10
  electron_maxstep = 300
  mixing_beta =   4.0000000000d-01
/
&IONS
  ion_dynamics = 'bfgs',
/
ATOMIC_SPECIES
Br     79.904   $pp
C      12.0107  $pp
Tc     98.0     $pp    
ATOMIC_POSITIONS crystal
Br           0.3333332865       0.6666665730       0.6458460017
Br           0.3333332865       0.6666665730       0.3541544229
C            0.0000000000       0.0000000000       0.4999999987
Tc           0.3333332865       0.6666665730       0.4151654486
Tc           0.3333332865       0.6666665730       0.5848345183
K_POINTS automatic
17 17 1 0 0 0
CELL_PARAMETERS angstrom
      2.9426199818       0.0000000000       0.0000000000  
     -1.4713099909       2.5483836579       0.0000000000  
      0.0000000000       0.0000000000      32.7809600830  

EOF
# Run pw.x for vc -relax calculation.
mpirun -np 4 pw.x <vc -relax.$pp.in > vc -relax.$pp.out
# End of for loop.
done
