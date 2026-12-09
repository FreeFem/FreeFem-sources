#!/usr/bin/env bash
# Feuille qui tombe : temps sequentiel contre distribue (np = 1..8).
# A lancer depuis examples/mpi :  bash bench_falling_leaf.sh
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   MS="20 30 40"  NPS="1 2 4 8"  REPS=3  NSTEPS=40  TMAX=900 (s, par execution)  OUT=fichier.txt
# Rester a m <= 40 : au-dela, adaptmesh (bamg) plante par intermittence.

EDP=${EDP:-$PWD/time_falling_leaf_stokes.edp}
MS=${MS:-"20 30 40"}
NPS=${NPS:-"1 2 4 8"}
REPS=${REPS:-3}
NSTEPS=${NSTEPS:-40}
TMAX=${TMAX:-900}
OUT=${OUT:-$PWD/bench_falling_leaf_$(date +%Y%m%d_%H%M).txt}

# Un seul thread par processus MPI : sinon BLAS/MUMPS se partagent les coeurs
# differemment selon np et les mesures ne sont plus comparables.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# feuille qui tombe : sequentiel / distribue  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# MS=$MS NPS=$NPS REPS=$REPS NSTEPS=$NSTEPS"
  echo "# RES;mode;m;np;pas;ntInit;ntFin;tTotal;tSolve;tCoef;tMesh;tDist;tTransfer;tAdapt;xc;yc;omega"
} > "$OUT"
T0=$(date +%s)
run() {   # run np mode m rep
  printf '%5ds  m=%-3s %-4s np=%s rep=%s\n' $(( $(date +%s) - T0 )) $3 $2 $1 $4
  res=$(timeout $TMAX ff-mpirun -np $1 "$EDP" -v 0 -ns -mode $2 -m $3 -nsteps $NSTEPS 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then echo "$line" >> "$OUT"
  else echo "# ECHEC rc=$rc mode=$2 m=$3 np=$1 rep=$4" | tee -a "$OUT"; fi
}
# Repetitions entrelacees : une derive de la machine touche toutes les configurations.
for m in $MS; do for rep in $(seq $REPS); do
  run 1 seq $m $rep
  for np in $NPS; do run $np dist $m $rep; done
done; done
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Synthese : mediane sur les repetitions, une ligne par (m, mode, np).
FMT="%3s %-4s %3s %4s | %7s %7s %7s %7s | %7s %7s %7s %7s %7s | %7s %7s %7s %7s | %7s %7s\n"
{
  echo
  echo "# SYNTHESE  temps en s (medianes, cumul sur les pas, max sur les rangs)"
  echo "#   total = boucle en temps ; adapt = adaptmesh seul (sequentiel, replique sur chaque rang)"
  echo "#   hors_ad = total - adapt ; hors_rem = total - adapt - mesh : hors remaillage sequentiel,"
  echo "#   c.-a-d. tout ce qui peut profiter du parallelisme"
  echo "#   solve = assemblage + resolution ; mesh = buildmesh (+ movemesh23) ; dist = distribute"
  echo "#   transf = [u1old,...] = [u1old,...] ; coef = coefficients et integrales"
  echo "#   acc_* = temps sequentiel / temps (meme m) ; xc, yc : position finale, a comparer entre lignes"
  printf "$FMT" m mode np reps total adapt hors_ad hors_rem solve mesh dist transf coef acc_tot acc_had acc_hrem acc_sol xc yc
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    function med(s,   a, n, i, j, t) { n = split(s, a, " ")
      for (i = 2; i <= n; ++i) { t = a[i] + 0; for (j = i - 1; j >= 1 && a[j] + 0 > t; --j) a[j+1] = a[j]; a[j+1] = t }
      return n ? a[int((n + 1) / 2)] : "" }
    function acc(s, k, c) { return (s in nr && md[k, c] > 0) ? sprintf("%.2f", md[s, c] / md[k, c]) : "-" }
    /^RES;/ { k = $3 FS $2 FS $4; if (!(k in nr)) ord[++nk] = k; nr[k]++
              for (c = 8; c <= 14; ++c) v[k, c] = v[k, c] " " $c
              v[k, 18] = v[k, 18] " " ($8 - $14)          # hors adaptmesh, par execution
              v[k, 19] = v[k, 19] " " ($8 - $14 - $11)    # hors remaillage (adaptmesh + buildmesh)
              xc[k] = $15; yc[k] = $16 }
    END {
      for (i = 1; i <= nk; ++i) { k = ord[i]
        for (c = 8; c <= 14; ++c) md[k, c] = med(v[k, c]); md[k, 18] = med(v[k, 18]); md[k, 19] = med(v[k, 19]) }
      for (i = 1; i <= nk; ++i) { k = ord[i]; split(k, f, ";"); s = f[1] FS "seq" FS "1"
        printf fmt, f[1], f[2], f[3], nr[k],
          sprintf("%.2f", md[k, 8]), sprintf("%.2f", md[k, 14]), sprintf("%.2f", md[k, 18]), sprintf("%.2f", md[k, 19]),
          sprintf("%.2f", md[k, 9]), sprintf("%.2f", md[k, 11]), sprintf("%.2f", md[k, 12]),
          sprintf("%.2f", md[k, 13]), sprintf("%.2f", md[k, 10]),
          acc(s, k, 8), acc(s, k, 18), acc(s, k, 19), acc(s, k, 9), sprintf("%.4f", xc[k]), sprintf("%.4f", yc[k]) }
    }' "$OUT" | sort -k1,1n -k2,2r -k3,3n
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
