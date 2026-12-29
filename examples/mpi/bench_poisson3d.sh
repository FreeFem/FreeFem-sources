#!/usr/bin/env bash
# Poisson 3D : temps sequentiel (UMFPACK) contre distribue (MUMPS, GenEO), np = 1..8.
# A lancer depuis examples/mpi :  bash bench_poisson3d.sh
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   MS="20 30 40 50"  SEQMAX=40 (pas de sequentiel au-dela : trop long)
#   NPS="1 2 4 8" (MUMPS)  GNPS="4 8" (GenEO, rentable a partir de 4 sous-domaines)
#   K=1 (P1 ou P2)  REPS=3  TMAX=900 (s, par execution)  OUT=fichier.txt

EDP=${EDP:-$PWD/time_poisson3d.edp}
MS=${MS:-"20 30 40 50"}
SEQMAX=${SEQMAX:-40}
NPS=${NPS:-"1 2 4 8"}
GNPS=${GNPS:-"4 8"}
K=${K:-1}
REPS=${REPS:-3}
TMAX=${TMAX:-900}
OUT=${OUT:-$PWD/bench_poisson3d_$(date +%Y%m%d_%H%M).txt}

# Un seul thread par processus MPI : sinon BLAS/MUMPS se partagent les coeurs
# differemment selon np et les mesures ne sont plus comparables.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# Poisson 3D : sequentiel / distribue  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# MS=$MS SEQMAX=$SEQMAX NPS=$NPS GNPS=$GNPS K=$K REPS=$REPS"
  echo "# RES;mode;solver;n;k;np;ndof;tTotal;tMesh;tDist;tAssemble;tSolve;err"
} > "$OUT"
T0=$(date +%s)
run() {   # run np mode solver n rep
  printf '%5ds  n=%-3s %-4s %-5s np=%s rep=%s\n' $(( $(date +%s) - T0 )) $4 $2 $3 $1 $5
  res=$(timeout $TMAX ff-mpirun -np $1 "$EDP" -v 0 -ns -mode $2 -solver $3 -n $4 -k $K 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then echo "$line" >> "$OUT"
  else echo "# ECHEC rc=$rc mode=$2 solver=$3 n=$4 np=$1 rep=$5" | tee -a "$OUT"; fi
}
# Du plus petit au plus grand ; repetitions entrelacees.
for n in $MS; do for rep in $(seq $REPS); do
  [ $n -le $SEQMAX ] && run 1 seq lu $n $rep
  for np in $NPS;  do run $np dist lu    $n $rep; done
  for np in $GNPS; do run $np dist geneo $n $rep; done
done; done
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Synthese : mediane sur les repetitions, une ligne par (n, config, np).
#   config : seq (UMFPACK), lu (MUMPS distribue), geneo (GMRES + GenEO)
FMT="%3s %-5s %3s %4s %8s | %7s %7s %7s %7s %7s | %7s %7s | %7s %7s | %8s\n"
{
  echo
  echo "# SYNTHESE  temps en s (medianes, max sur les rangs)"
  echo "#   total = mesh + dist + asm + solve ; mesh = cube() global ; dist = distribute + fespace"
  echo "#   asm = assemblage matrice + second membre ; solve = factorisation/preconditionneur + resolution"
  echo "#   accS_* = temps seq (UMFPACK) / temps ; accP_* = temps MUMPS np=1 / temps (meme n)"
  echo "#   err = erreur L2 relative a la solution exacte (doit etre identique sur une meme ligne n)"
  printf "$FMT" n config np reps ndof total mesh dist asm solve accS_tot accS_sol accP_tot accP_sol err
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    function med(s,   a, n, i, j, t) { n = split(s, a, " ")
      for (i = 2; i <= n; ++i) { t = a[i] + 0; for (j = i - 1; j >= 1 && a[j] + 0 > t; --j) a[j+1] = a[j]; a[j+1] = t }
      return n ? a[int((n + 1) / 2)] : "" }
    function acc(r, k, c) { return (r in nr && md[k, c] > 0) ? sprintf("%.2f", md[r, c] / md[k, c]) : "-" }
    /^RES;/ { cfg = ($2 == "seq") ? "seq" : $3
              k = $4 FS cfg FS $6; if (!(k in nr)) ord[++nk] = k; nr[k]++
              for (c = 8; c <= 12; ++c) v[k, c] = v[k, c] " " $c
              nd[k] = $7; er[k] = $13 }
    END {
      for (i = 1; i <= nk; ++i) { k = ord[i]; for (c = 8; c <= 12; ++c) md[k, c] = med(v[k, c]) }
      for (i = 1; i <= nk; ++i) { k = ord[i]; split(k, f, ";")
        rs = f[1] FS "seq" FS "1"; rp = f[1] FS "lu" FS "1"
        printf fmt, f[1], f[2], f[3], nr[k], nd[k],
          sprintf("%.2f", md[k, 8]), sprintf("%.2f", md[k, 9]), sprintf("%.2f", md[k, 10]),
          sprintf("%.2f", md[k, 11]), sprintf("%.2f", md[k, 12]),
          acc(rs, k, 8), acc(rs, k, 12), acc(rp, k, 8), acc(rp, k, 12), sprintf("%.2e", er[k]) }
    }' "$OUT" | sort -k1,1n -k2,2r -k3,3n
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
