======================================================
DOCK version  : 3.8
Compiled      : 20261009
Run date/time : 20261008  182335.7
User          : zack
Host          : epyc-A40.cluster.ucsf.bkslab.org
======================================================

Solvation type           : context-dependent ligand desolvation
GIST scoring             : not used (db2 confs not sorted)
Ligand recombination     : no mix-n-match
Internal dist. clashes   : checked
Premax scoring           : not used
Cluster/match sph scoring: not used
Search method            : normal (no a* search)
Distance tolerance       : dislim= 0.0500  maxnodes=   4  minnodes=   4
Matching method          :  2
Distance step            : disstep= 0.0500  dismax= 0.5000  matchgoal=    1000
Timeout                  :    10.00 s
Receptor spheres         : dockfiles/matching_spheres.sph
Input ligand: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128KX.0.N.db2.gz
Grid size (DelPhi/Qnifft):    61
Receptor desolvation     : not used
VdW parameters           : dockfiles/vdw.parms.amb.mindock
Max VdW (flexible group) :   10.0
Max VdW (rigid component):   10.0
Max total energy (output):  100.0
Atom count range         : natmin=    4  natmax=  100

======================================================
Number of poses saved during processing   =     3
Number of poses written    =     3
Pose ranking energy term : total energy -- sum of all active terms (total)
Poses are sorted in ascending order by this term.
All component scores are still written to output.
Output file              : test.mol2.gz
======================================================

OUTDOCK flush interval   : every   100 lines
Ligand source file log   : yes
Hydrogens                : always written out
Interpolation            : trilinear (always)
Rec. desolv. scale       :  0.0000
GIST voxel volume        : auto (calculated from dx file)
Ligand internal E scale  :  0.0000
Receptor group           :  1
Desolvation grid         : dockfiles/ligand.desolv.heavy
H desolvation grid       : dockfiles/ligand.desolv.hydrogen
DelPhi grid              : dockfiles/trim.electrostatics.phi
Rec. desolvation         : not used
GIST grid                : not used
Bump map                 : dockfiles/vdw.bmp
VdW grid                 : dockfiles/vdw.vdw
Receptor energy          :  0.0000
Score write cutoff       :   1.0000E+07
                           Poses scoring worse than this are not written.
                           Caution: intended for prospective use.
Min grid limits          :     -32.2990     -9.4280     15.4240
Max grid limits          :      -6.2990     19.4402     42.4240
Grid read status         : first set read successfully
Sphere file colors       :    12
Receptor spheres         :   45
Maximum receptor
  sphere-sphere distance :   12.8660364
Cluster    1                  :    45 spheres
 9001 9002 9003 9004 9005 9006 9007 9008 9009 9010 9011 9012 9013 9014 9015
 9016 9017 9018 9019 9020 9021 9022 9023 9024 9025 9026 9027 9028 9029 9030
 9031 9032 9033 9034 9035 9036 9037 9038 9039 9040 9041 9042 9043 9044 9045

 test          -1
  mol#           id_num     flexiblecode  matched    nscored    time hac    setnum    matnum   rank charge    elect +  gist +   vdW + psol +  asol + tStrain + mStrain + rec_d + r_hyd =    Total
     1 NCgg00000128KX.0 1                    1010      73780    0.07  16        22       542      1      0.00   -12.31    0.00  -17.71   3.99   -0.88    3.82    2.33    0.00    0.00    -26.90
     1 NCgg00000128KX.0 1                    1010      73780    0.07  16        31       542      2      0.00   -12.36    0.00  -17.53   3.96   -0.81    4.23    2.73    0.00    0.00    -26.74
     1 NCgg00000128KX.0 1                    1010      73780    0.07  16        35       542      3      0.00   -11.51    0.00  -17.26   3.94   -1.04    3.62    2.64    0.00    0.00    -25.87
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128KX.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128L1.0.N.db2.gz
     2 NCgg00000128L1.0 1                    1010      73875    0.07  16        10       542      1      0.00   -12.00    0.00  -15.82   3.93   -0.89    1.50    0.90    0.00    0.00    -24.77
     2 NCgg00000128L1.0 1                    1010      73875    0.07  16        35       542      2      0.00   -11.96    0.00  -15.75   3.81   -0.77    3.63    2.73    0.00    0.00    -24.67
     2 NCgg00000128L1.0 1                    1010      73875    0.07  16         1       542      3      0.00   -10.24    0.00  -16.46   3.71   -0.69    1.20    0.61    0.00    0.00    -23.69
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128L1.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128mV.0.N.db2.gz
     3 NCgg00000128mV.0 1                    1001       7373    0.05  16         2       987      1      0.00    -7.77    0.00  -14.37   1.83   -1.09    2.44    2.12    0.00    0.00    -21.40
     3 NCgg00000128mV.0 1                    1001       7373    0.05  16         4       889      2      0.00    -6.14    0.00  -16.78   2.97   -0.63    2.93    2.61    0.00    0.00    -20.57
     3 NCgg00000128mV.0 1                    1001       7373    0.05  16         1       889      3      0.00    -8.28    0.00  -11.67   3.61   -1.18    3.28    2.61    0.00    0.00    -17.52
     4 NCgg00000128mV.0 1                    1003       6685    0.05  16         4       229      1      0.00    -8.72    0.00  -14.34   4.12   -0.61    2.93    2.61    0.00    0.00    -19.56
     4 NCgg00000128mV.0 1                    1003       6685    0.05  16         1       856      2      0.00    -5.61    0.00  -14.27   2.79   -1.05    3.28    2.61    0.00    0.00    -18.13
     4 NCgg00000128mV.0 1                    1003       6685    0.05  16         1       463      3      0.00    -7.06    0.00  -13.46   2.97   -0.35    3.28    2.61    0.00    0.00    -17.90
     5 NCgg00000128mV.0 1                    1010      10001    0.05  16         3       520      1      0.00    -8.87    0.00  -15.04   3.25   -1.00    2.79    2.12    0.00    0.00    -21.67
     5 NCgg00000128mV.0 1                    1010      10001    0.05  16         3       785      2      0.00    -9.76    0.00  -12.48   3.31   -0.66    2.79    2.12    0.00    0.00    -19.59
     5 NCgg00000128mV.0 1                    1010      10001    0.05  16         1       520      3      0.00    -6.46    0.00  -13.49   2.98   -0.53    3.28    2.61    0.00    0.00    -17.50
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000128mV.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg000001297L.0.N.db2.gz
     6 NCgg000001297L.0 1                    1000      11692    0.03  16         8       642      1      0.00    -7.82    0.00  -17.11   3.16   -2.43    0.98    0.97    0.00    0.00    -24.20
     6 NCgg000001297L.0 1                    1000      11692    0.03  16         1       356      2      0.00    -8.42    0.00  -17.80   4.44   -1.94    0.01    0.01    0.00    0.00    -23.72
     6 NCgg000001297L.0 1                    1000      11692    0.03  16         8       915      3      0.00    -6.87    0.00  -17.49   3.03   -2.35    0.98    0.97    0.00    0.00    -23.68
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg000001297L.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129nC.0.N.db2.gz
     7 NCgg00000129nC.0 1                    1006      22921    0.04  16         4       478      1      0.00   -12.83    0.00  -18.04   4.62   -2.44    1.47    1.07    0.00    0.00    -28.70
     7 NCgg00000129nC.0 1                    1006      22921    0.04  16         4       623      2      0.00   -10.47    0.00  -16.71   4.24   -2.56    1.47    1.07    0.00    0.00    -25.50
     7 NCgg00000129nC.0 1                    1006      22921    0.04  16        15       888      3      0.00   -12.11    0.00  -12.50   3.70   -2.28    1.55    1.15    0.00    0.00    -23.20
     8 NCgg00000129nC.0 1                    1026      72876    0.04  16         4       936      1      0.00   -16.37    0.00  -14.51   5.08   -1.63    1.47    1.07    0.00    0.00    -27.43
     8 NCgg00000129nC.0 1                    1026      72876    0.04  16         4       440      2      0.00   -16.32    0.00  -14.54   5.09   -1.63    1.47    1.07    0.00    0.00    -27.39
     8 NCgg00000129nC.0 1                    1026      72876    0.04  16         4       937      3      0.00   -16.70    0.00  -14.10   5.06   -1.63    1.47    1.07    0.00    0.00    -27.36
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129nC.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129qA.0.N.db2.gz
     9 NCgg00000129qA.0 1                    1019     111959    0.09  16        16       329      1      0.00    -9.61    0.00  -10.25   3.59   -1.31    5.33    2.34    0.00    0.00    -17.59
     9 NCgg00000129qA.0 1                    1019     111959    0.09  16         8       460      2      0.00    -7.51    0.00  -13.58   4.90   -1.18    1.87    0.92    0.00    0.00    -17.36
     9 NCgg00000129qA.0 1                    1019     111959    0.09  16         2       645      3      0.00    -8.00    0.00  -10.03   2.80   -0.96    3.10    1.21    0.00    0.00    -16.19
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129qA.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129qD.0.N.db2.gz
    10 NCgg00000129qD.0 1                    1019     105200    0.08  16        14       303      1      0.00    -3.24    0.00  -18.56   5.77   -1.57    3.03    1.21    0.00    0.00    -17.60
    10 NCgg00000129qD.0 1                    1019     105200    0.08  16        15       303      2      0.00    -2.98    0.00  -18.48   5.54   -1.38    2.99    1.21    0.00    0.00    -17.29
    10 NCgg00000129qD.0 1                    1019     105200    0.08  16        16       307      3      0.00    -4.42    0.00  -16.89   5.53   -1.34    2.12    0.89    0.00    0.00    -17.12
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000129qD.0.N.db2.gz
 open the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000317gX.0.N.db2.gz
    11 NCgg00000317gX.0 1                    1000       6320    0.03  16         2       248      1      0.00    -8.74    0.00  -15.01   4.31   -0.49    2.06    1.87    0.00    0.00    -19.93
    11 NCgg00000317gX.0 1                    1000       6320    0.03  16         4       248      2      0.00    -8.75    0.00  -14.67   4.33   -0.42    2.06    1.87    0.00    0.00    -19.50
    11 NCgg00000317gX.0 1                    1000       6320    0.03  16         2       319      3      0.00    -7.89    0.00  -15.25   4.36   -0.51    2.06    1.87    0.00    0.00    -19.30
    12 NCgg00000317gX.0 1                    1003       7478    0.02  16         3       583      1      0.00    -3.99    0.00  -21.16   3.95   -1.60    2.07    1.87    0.00    0.00    -22.80
    12 NCgg00000317gX.0 1                    1003       7478    0.02  16         3       204      2      0.00    -3.79    0.00  -21.40   4.03   -1.58    2.07    1.87    0.00    0.00    -22.75
    12 NCgg00000317gX.0 1                    1003       7478    0.02  16         3       557      3      0.00    -3.90    0.00  -21.20   3.95   -1.60    2.07    1.87    0.00    0.00    -22.74
 close the file: zinc22_H16P100-N-aaaaaa_public_test_molecules/ZINCgg00000317gX.0.N.db2.gz

End of file encountered
Reached end of split_database_index file
Closed SDIFILE

======================================================
Total minimization steps =                          0
Total number of hierarchies:                       12
Total number of orients (matches):              12107
Total number of conformations (sets):             189
Total number of nodes (confs):                    652
Total number of complexes:                     187177
Date and Time: 20261008 182336.5
elapsed time (sec):        0.7852  (hour):     0.0002
