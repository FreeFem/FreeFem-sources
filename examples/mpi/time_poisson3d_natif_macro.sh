#!/usr/bin/env bash
# Poisson 3D parallele : macro_ddm + PETSc a la main contre natif (Mat, problem).
# A lancer depuis examples/mpi :  bash bench_poisson3d_natif_macro.sh
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   IMPLS="macro natmat natsolve"  SOLVERS="lu gamg"
#   MS="20 30 40 50"   tailles pour tous les solveurs
#   GMS="60 80"        tailles supplementaires pour gamg seul (MUMPS trop long)
#   NPS="1 2 4 8"  K=1  RTOL=1e-8  REPS=3  TMAX=900 (s, par execution)  OUT=fichier.txt

EDP=${EDP:-$PWD/time_poisson3d_natif_macro.edp}
IMPLS=${IMPLS:-"macro natmat natsolve"}
SOLVERS=${SOLVERS:-"lu gamg"}
MS=${MS:-"20 30 40"}
GMS=${GMS-"60 80"}
NPS=${NPS:-"1 2 4 8"}
K=${K:-1}
RTOL=${RTOL:-1e-8}
REPS=${REPS:-3}
TMAX=${TMAX:-900}
OUT=${OUT:-$PWD/bench_poisson3d_natif_macro_$(date +%Y%m%d_%H%M).txt}

# Pics memoire stables (seuils glibc fixes) ; un seul thread par processus MPI.
export MALLOC_MMAP_THRESHOLD_=131072 MALLOC_TRIM_THRESHOLD_=131072
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# Poisson 3D : macro_ddm / natif  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# IMPLS=$IMPLS SOLVERS=$SOLVERS MS=$MS GMS=$GMS NPS=$NPS K=$K RTOL=$RTOL REPS=$REPS"
  echo "# RES;impl;solver;n;k;np;ndof;tTotal;tMesh;tDist;tAssemble;tSetup;tSolve;tSolve2;its;reason;err;picMax;picSum"
} > "$OUT"
T0=$(date +%s)
run() {   # run np impl solver n rep
  printf '%5ds  n=%-3s %-8s %-4s np=%s rep=%s\n' $(( $(date +%s) - T0 )) $4 $2 $3 $1 $5
  res=$(timeout $TMAX ff-mpirun -np $1 "$EDP" -v 0 -ns -impl $2 -solver $3 -n $4 -k $K -rtol $RTOL 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then
    echo "$line" >> "$OUT"
    [ "$(cut -d';' -f16 <<< "$line")" -gt 0 ] || echo "# NON CONVERGE impl=$2 solver=$3 n=$4 np=$1 rep=$5" | tee -a "$OUT"
  else echo "# ECHEC rc=$rc impl=$2 solver=$3 n=$4 np=$1 rep=$5" | tee -a "$OUT"; fi
}
# Du plus petit au plus grand ; repetitions entrelacees ; pour chaque
# (solveur, np), les ecritures se suivent : une derive de la machine les
# touche toutes de la meme facon.
for n in $MS $GMS; do for rep in $(seq $REPS); do
  for s in $SOLVERS; do
    [ "$s" != gamg ] && [[ " $MS " != *" $n "* ]] && continue
    for np in $NPS; do for i in $IMPLS; do run $np $i $s $n $rep; done; done
  done
done; done
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Synthese : mediane sur les repetitions, une ligne par (n, solveur, np, ecriture).
FMT="%3s %-4s %3s %-8s %4s %8s %4s | %7s %7s %7s %7s %7s %7s | %7s %7s | %7s %7s | %7s %7s %7s | %8s\n"
{
  echo
  echo "# SYNTHESE  temps en s (medianes, max sur les rangs)"
  echo "#   total = mesh + dist + asm + setup + solve1 ; mesh = cube() global"
  echo "#   dist = MatCreate + fespace (macro), distribute + fespace (natmat, natsolve)"
  echo "#   asm = A = vPb + second membre ; setup = KSPSetUp ; solve1 = premiere resolution"
  echo "#   natsolve : un seul appel Pb, asm et setup '-' et solve1 = asm + setup + solve"
  echo "#   resol = asm + setup + solve1 (comparable entre les trois ecritures)"
  echo "#   solve2 = seconde resolution, preconditionneur reutilise (natsolve : second membre reassemble)"
  echo "#   r_tot, r_res = ce cas / macro (meme n, solveur, np) : > 1 si plus lent que macro_ddm"
  echo "#   pic = hausse du pic resident (Mo), max sur les rangs / somme ; r_pic = picSum / picSum de macro"
  echo "#   err = erreur L2 relative a la solution exacte (doit etre identique sur un meme n)"
  printf "$FMT" n solv np impl reps ndof its total mesh dist asm setup solve1 resol solve2 r_tot r_res picMax picSum r_pic err
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    function med(s,   a, n, i, j, t) { n = split(s, a, " ")
      for (i = 2; i <= n; ++i) { t = a[i] + 0; for (j = i - 1; j >= 1 && a[j] + 0 > t; --j) a[j+1] = a[j]; a[j+1] = t }
      return n ? a[int((n + 1) / 2)] : "" }
    function rat(r, k, c) { return (r in nr && md[r, c] > 0) ? sprintf("%.2f", md[k, c] / md[r, c]) : "-" }
    function ft(x, d) { return (x < 0) ? "-" : sprintf("%." d "f", x) }
    /^RES;/ { k = $4 FS $3 FS $6 FS $2; if (!(k in nr)) ord[++nk] = k; nr[k]++
              for (c = 8; c <= 15; ++c) v[k, c] = v[k, c] " " $c
              v[k, 18] = v[k, 18] " " $18; v[k, 19] = v[k, 19] " " $19
              v[k, 20] = v[k, 20] " " ($11 < 0 ? $13 : $11 + $12 + $13)   # resol
              nd[k] = $7; er[k] = $17 }
    END {
      for (i = 1; i <= nk; ++i) { k = ord[i]; for (c = 8; c <= 20; ++c) if ((k, c) in v) md[k, c] = med(v[k, c]) }
      for (i = 1; i <= nk; ++i) { k = ord[i]; split(k, f, ";")
        r = f[1] FS f[2] FS f[3] FS "macro"
        printf fmt, f[1], f[2], f[3], f[4], nr[k], nd[k], md[k, 15],
          ft(md[k, 8], 2), ft(md[k, 9], 2), ft(md[k, 10], 2), ft(md[k, 11], 2), ft(md[k, 12], 3), ft(md[k, 13], 3),
          ft(md[k, 20], 3), ft(md[k, 14], 3), rat(r, k, 8), rat(r, k, 20),
          ft(md[k, 18], 1), ft(md[k, 19], 1), rat(r, k, 19), sprintf("%.2e", er[k]) }
    }' "$OUT" | sort -k1,1n -k2,2r -k3,3n -k4,4
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
