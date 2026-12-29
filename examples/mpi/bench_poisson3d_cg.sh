#!/usr/bin/env bash
# Poisson 3D distribue : MUMPS contre CG + GAMG (et CG + GenEO), np = 1..8.
# A lancer depuis examples/mpi :  bash bench_poisson3d_cg.sh
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   MS="20 30 40 50"   tailles communes aux trois solveurs
#   GMS="60 80"        tailles supplementaires pour GAMG seul (MUMPS np=1 trop long)
#   NPS="1 2 4 8"      (lu, gamg)   GNPS="2 4 8" (geneo ; GNPS="" pour l'omettre)
#   K=1 (P1 ou P2)  NEV=10  RTOL=1e-8  REPS=3  TMAX=900 (s, par execution)  OUT=fichier.txt

EDP=${EDP:-$PWD/time_poisson3d_cg.edp}
MS=${MS:-"20 30 40 50"}
GMS=${GMS:-"60 80"}
NPS=${NPS:-"1 2 4 8"}
GNPS=${GNPS-""}
K=${K:-1}
NEV=${NEV:-10}
RTOL=${RTOL:-1e-8}
REPS=${REPS:-3}
TMAX=${TMAX:-900}
OUT=${OUT:-$PWD/bench_poisson3d_cg_$(date +%Y%m%d_%H%M).txt}

# Un seul thread par processus MPI : sinon BLAS/MUMPS se partagent les coeurs
# differemment selon np et les mesures ne sont plus comparables.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# Poisson 3D distribue : MUMPS / CG+GAMG / CG+GenEO  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# MS=$MS GMS=$GMS NPS=$NPS GNPS=$GNPS K=$K NEV=$NEV RTOL=$RTOL REPS=$REPS"
  echo "# RES;solver;n;k;np;ndof;tTotal;tMesh;tDist;tAssemble;tSetup;tSolve;tSolve2;its;reason;err"
} > "$OUT"
T0=$(date +%s)
run() {   # run np solver n rep
  printf '%5ds  n=%-3s %-5s np=%s rep=%s\n' $(( $(date +%s) - T0 )) $3 $2 $1 $4
  res=$(timeout $TMAX ff-mpirun -np $1 "$EDP" -v 0 -ns -solver $2 -n $3 -k $K -nev $NEV -rtol $RTOL 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then
    echo "$line" >> "$OUT"
    [ "$(cut -d';' -f15 <<< "$line")" -gt 0 ] || echo "# NON CONVERGE solver=$2 n=$3 np=$1 rep=$4" | tee -a "$OUT"
  else echo "# ECHEC rc=$rc solver=$2 n=$3 np=$1 rep=$4" | tee -a "$OUT"; fi
}
# Du plus petit au plus grand ; repetitions entrelacees.
for n in $MS $GMS; do for rep in $(seq $REPS); do
  for np in $NPS; do run $np gamg $n $rep; done
  if [[ " $MS " == *" $n "* ]]; then
    for np in $NPS;  do run $np lu    $n $rep; done
    for np in $GNPS; do run $np geneo $n $rep; done
  fi
done; done
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Synthese : mediane sur les repetitions, une ligne par (n, solveur, np).
FMT="%3s %-5s %3s %4s %8s %4s | %7s %7s %7s %7s | %7s %7s %7s %7s %7s | %7s %7s %7s | %8s\n"
{
  echo
  echo "# SYNTHESE  temps en s (medianes, max sur les rangs)"
  echo "#   total = mesh + dist + asm + setup + solve1 ; mesh = cube() global ; dist = distribute + fespace"
  echo "#   setup = set(A, setup = true) (KSPSetUp) ; solve1 = premiere resolution ;"
  echo "#   solve2 = seconde resolution, preconditionneur reutilise"
  echo "#   setupE = setup + solve1 - solve2 : setup effectif (GenEO finit ses sous-solveurs au premier solve)"
  echo "#   resol = setup + solve1 : cout complet du solveur pour une resolution"
  echo "#   its = iterations de CG (1 pour lu) ; doit rester ~constant en np et n pour un bon preconditionneur"
  echo "#   aLU_tot, aLU_res = MUMPS np=1 / ce cas (total, resol) ; aG_res = CG+GAMG np=1 / ce cas (resol)"
  echo "#   err = erreur L2 relative a la solution exacte (doit etre identique sur une meme ligne n)"
  printf "$FMT" n solv np reps ndof its total mesh dist asm setup solve1 solve2 setupE resol aLU_tot aLU_res aG_res err
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    function med(s,   a, n, i, j, t) { n = split(s, a, " ")
      for (i = 2; i <= n; ++i) { t = a[i] + 0; for (j = i - 1; j >= 1 && a[j] + 0 > t; --j) a[j+1] = a[j]; a[j+1] = t }
      return n ? a[int((n + 1) / 2)] : "" }
    function acc(r, k, c) { return (r in nr && md[k, c] > 0) ? sprintf("%.2f", md[r, c] / md[k, c]) : "-" }
    function f2(x) { return sprintf("%.2f", x) }
    function f3(x) { return sprintf("%.3f", x) }
    /^RES;/ { k = $3 FS $2 FS $5; if (!(k in nr)) ord[++nk] = k; nr[k]++
              for (c = 7; c <= 14; ++c) v[k, c] = v[k, c] " " $c
              v[k, 17] = v[k, 17] " " ($11 + $12 - $13)     # setupE
              v[k, 18] = v[k, 18] " " ($11 + $12)           # resol
              nd[k] = $6; er[k] = $16 }
    END {
      for (i = 1; i <= nk; ++i) { k = ord[i]; for (c = 7; c <= 18; ++c) if ((k, c) in v) md[k, c] = med(v[k, c]) }
      for (i = 1; i <= nk; ++i) { k = ord[i]; split(k, f, ";")
        rl = f[1] FS "lu" FS "1"; rg = f[1] FS "gamg" FS "1"
        printf fmt, f[1], f[2], f[3], nr[k], nd[k], md[k, 14],
          f2(md[k, 7]), f2(md[k, 8]), f2(md[k, 9]), f2(md[k, 10]),
          f3(md[k, 11]), f3(md[k, 12]), f3(md[k, 13]), f3(md[k, 17]), f3(md[k, 18]),
          acc(rl, k, 7), acc(rl, k, 18), acc(rg, k, 18), sprintf("%.2e", er[k]) }
    }' "$OUT" | sort -k1,1n -k2,2r -k3,3n
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
