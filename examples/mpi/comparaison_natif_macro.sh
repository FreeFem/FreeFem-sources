#!/usr/bin/env bash
# Comparaison natif / macro_ddm : temps et memoire, un processus neuf par mesure.
# A lancer depuis examples/mpi :  bash compare_natif_macro.sh
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   NPS="1 2 4 8"  NS="10 14"  GEOMS="1 2"  PAIRS="P1P2 P3P1"
#   IMPLS="macro direct macromat plan natmat"  NREP=5  TMAX=1200 (s)  OUT=fichier.txt

EDP=${EDP:-$PWD/time_comparison_natif_macro_ddm.edp}
NPS=${NPS:-"1 2 4 8"}
NS=${NS:-"10 14"}
GEOMS=${GEOMS:-"1 2"}
PAIRS=${PAIRS:-"P1P2 P3P1"}
IMPLS=${IMPLS:-"macro direct macromat plan natmat"}
NREP=${NREP:-5}
TMAX=${TMAX:-1200}
OUT=${OUT:-$PWD/comparaison_natif_macro_$(date +%Y%m%d_%H%M).txt}

# Seuils glibc fixes : sans eux, les pics dependent de l'historique de l'allocateur.
# Un thread par processus MPI : sinon BLAS/MUMPS se partagent les coeurs selon np.
export MALLOC_MMAP_THRESHOLD_=131072 MALLOC_TRIM_THRESHOLD_=131072
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# comparaison natif / macro_ddm  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# NPS=$NPS NS=$NS GEOMS=$GEOMS PAIRS=$PAIRS IMPLS=$IMPLS NREP=$NREP"
  echo "# RES;impl;geom;n;np;couple;ddlSrc;ddlDst;t;picMax;picSum;retenuMax;retenuSum;err;tApply"
} > "$OUT"
T0=$(date +%s)
# Du moins cher au plus cher : un arret en cours de route garde les petits cas.
for n in $NS; do for g in $GEOMS; do for np in $NPS; do for p in $PAIRS; do for impl in $IMPLS; do
  printf '%5ds  n=%-3s geom=%s np=%-2s %s %-8s\n' $(( $(date +%s) - T0 )) $n $g $np $p $impl
  res=$(timeout $TMAX ff-mpirun -np $np "$EDP" -v 0 -ns -impl $impl -pair $p -geom $g -n $n -nrep $NREP 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then echo "$line" >> "$OUT"
  else echo "# ECHEC rc=$rc impl=$impl geom=$g n=$n np=$np couple=$p" | tee -a "$OUT"; fi
done; done; done; done; done
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Tableau de synthese : une ligne par (geom, n, couple, np).
FMT="%-4s %3s %-4s %2s | %8s %8s %6s | %8s %8s %8s %6s %6s | %8s %8s %8s %6s | %6s | %6s %6s %6s %6s | %6s %6s %6s | %7s %7s\n"
{
  echo
  echo "# SYNTHESE  temps en s (max sur les rangs), memoire en Mo (rang le plus charge)"
  echo "#  TRANSFERT PONCTUEL : vec = VecInterpolate (macro_ddm), dir = interpolateD direct (natif)"
  echo "#     g1 = vec / dir"
  echo "#  TRANSFERT REUTILISE, construction : mmat = MatCreate x2 + MatInterpolate (macro_ddm),"
  echo "#     plan = transferPlan, nmat = transferPlan + interpolateMat + constructor (natif)"
  echo "#     gB = mmat / plan ; gBm = mmat / nmat (matrice contre matrice)"
  echo "#  TRANSFERT REUTILISE, une application : Amac = P*u macro_ddm, Apl = rejeu du plan,"
  echo "#     Anat = P*u natif ; gA = Amac / Apl"
  echo "#  amort = dir / Apl : gain du plan natif sur un transfert direct (le gain honnete du plan)"
  echo "#  pic_* = hausse du pic pendant l operation ; ret_* = memoire gardee (matrice, plan)"
  echo "#  np = 1 : macro_ddm se reduit a une interpolation sequentielle (macro_ddm.idp, mpiSize == 1)"
  printf "$FMT" geom n cpl np vec dir g1 mmat plan nmat gB gBm Amac Apl Anat gA amort \
         pic_vec pic_dir pic_mm pic_pl ret_mm ret_pl ret_nm errM errN
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    /^RES;/ { k = $3 FS $4 FS $6 FS $5; if (!(k in key)) { key[k] = 1; ord[++nk] = k }
              t[k,$2] = $9; pic[k,$2] = $10; ret[k,$2] = $12; err[k,$2] = $14; ap[k,$2] = $15 }
    function r(a, b) { if (!(b > 0) || a == "") return "-"; return sprintf(a / b >= 10 ? "%.0f" : "%.2g", a / b) }
    function v(x, f) { return x == "" ? "-" : sprintf(f, x) }
    function mx(a, b) { return (a == "") ? b : ((b == "" || a + 0 > b + 0) ? a : b) }
    END {
      for (i = 1; i <= nk; ++i) { k = ord[i]; split(k, f, ";")
        eM = mx(err[k,"macro"], err[k,"macromat"])
        eN = mx(mx(err[k,"direct"], err[k,"plan"]), err[k,"natmat"])
        printf fmt, f[1], f[2], f[3], f[4],
          v(t[k,"macro"], "%.3g"), v(t[k,"direct"], "%.3g"), r(t[k,"macro"], t[k,"direct"]),
          v(t[k,"macromat"], "%.3g"), v(t[k,"plan"], "%.3g"), v(t[k,"natmat"], "%.3g"),
          r(t[k,"macromat"], t[k,"plan"]), r(t[k,"macromat"], t[k,"natmat"]),
          v(ap[k,"macromat"], "%.3g"), v(ap[k,"plan"], "%.3g"), v(ap[k,"natmat"], "%.3g"),
          r(ap[k,"macromat"], ap[k,"plan"]), r(t[k,"direct"], ap[k,"plan"]),
          v(pic[k,"macro"], "%.2f"), v(pic[k,"direct"], "%.2f"), v(pic[k,"macromat"], "%.2f"), v(pic[k,"plan"], "%.2f"),
          v(ret[k,"macromat"], "%.2f"), v(ret[k,"plan"], "%.2f"), v(ret[k,"natmat"], "%.2f"),
          v(eM, "%.1e"), v(eN, "%.1e") }
    }' "$OUT" | sort -k1,1 -k2,2n -k3,3 -k4,4n
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
