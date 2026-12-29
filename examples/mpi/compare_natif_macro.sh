#!/usr/bin/env bash
# Comparaison natif / macro_ddm : temps et memoire, un processus neuf par mesure.
# A lancer depuis examples/mpi :  bash compare_natif_macro.sh
#
# Deux campagnes :
#  1. BALAYAGE (tendance en np) : NS, GEOMS, PAIRS, NPS.
#  2. GRAND CAS (>= 1e6 DDL) : cube(NL) avec P3 d'un cote (NL=33 : ~1.1e6 DDL),
#     couples LPAIRS ; natif a tous les NPS, macro_ddm aux seuls LNPS_MACRO et
#     LPAIRS_MACRO : un appel macro_ddm y coute 2,5 min (P1P3) a 10 min (P3P1)
#     a np = 8. LPAIRS_MACRO="P1P3 P3P1" ajoute environ 20 min.
# Repetitions : REPS pour le natif (millisecondes : bruit), REPS_MACRO pour
# macro_ddm (secondes a minutes : bruit relatif faible). Mediane en synthese.
#
# Reglages (variables d'environnement, valeurs par defaut ci-dessous) :
#   NPS="1 2 4 8"  NS="14"  GEOMS="1 2"  PAIRS="P1P2 P3P1"
#   NL=33  LPAIRS="P1P3 P3P1"  LPAIRS_MACRO="P1P3"  LNPS_MACRO="8"  LARGE=1 (0 : pas de grand cas)
#   REPS=3  REPS_MACRO=1  NREP=5 (applications chronometrees par execution)
#   TMAX=2400 (s, par execution)  OUT=fichier.txt

EDP=${EDP:-$PWD/time_comparison_natif_macro_ddm.edp}
NPS=${NPS:-"1 2 4 8"}
NS=${NS:-"14"}
GEOMS=${GEOMS:-"1 2"}
PAIRS=${PAIRS:-"P1P2 P3P1"}
LARGE=${LARGE:-1}
NL=${NL:-33}
LPAIRS=${LPAIRS:-"P1P3 P3P1"}
LNPS_MACRO=${LNPS_MACRO:-"8"}
LPAIRS_MACRO=${LPAIRS_MACRO:-"P1P3"}
REPS=${REPS:-3}
REPS_MACRO=${REPS_MACRO:-1}
NREP=${NREP:-5}
TMAX=${TMAX:-2400}
OUT=${OUT:-$PWD/comparaison_natif_macro_$(date +%Y%m%d_%H%M).txt}
NATIVE="direct plan natmat"
MACRO="macro macromat"

# Seuils glibc fixes : sans eux, les pics dependent de l'historique de l'allocateur.
# Un thread par processus MPI : sinon BLAS/MUMPS se partagent les coeurs selon np.
export MALLOC_MMAP_THRESHOLD_=131072 MALLOC_TRIM_THRESHOLD_=131072
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

if [ ! -f "$EDP" ]; then echo "introuvable : $EDP (lancer depuis examples/mpi ou fixer EDP)"; else
{
  echo "# comparaison natif / macro_ddm  $(date)  $(hostname)  $(nproc) coeurs"
  echo "# NPS=$NPS NS=$NS GEOMS=$GEOMS PAIRS=$PAIRS | LARGE=$LARGE NL=$NL LPAIRS=$LPAIRS LNPS_MACRO=$LNPS_MACRO LPAIRS_MACRO=$LPAIRS_MACRO"
  echo "# REPS=$REPS REPS_MACRO=$REPS_MACRO NREP=$NREP"
  echo "# RES;impl;geom;n;np;couple;ddlSrc;ddlDst;t;picMax;picSum;retenuMax;retenuSum;err;tApply;ndofSrc;ndofDst"
} > "$OUT"
T0=$(date +%s)
run() {   # run impl geom n np pair rep
  printf '%5ds  n=%-3s geom=%s np=%-2s %s %-8s rep=%s\n' $(( $(date +%s) - T0 )) $3 $2 $4 $5 $1 $6
  res=$(timeout $TMAX ff-mpirun -np $4 "$EDP" -v 0 -ns -impl $1 -pair $5 -geom $2 -n $3 -nrep $NREP 2>&1)
  rc=$?
  line=$(grep '^RES;' <<< "$res")
  if [ $rc -eq 0 ] && [ -n "$line" ]; then echo "$line" >> "$OUT"
  else echo "# ECHEC rc=$rc impl=$1 geom=$2 n=$3 np=$4 couple=$5 rep=$6" | tee -a "$OUT"; fi
}
# 1. Balayage. Repetitions entrelacees : une derive de la machine touche toutes les configurations.
for n in $NS; do for g in $GEOMS; do for rep in $(seq $REPS); do
  for np in $NPS; do for p in $PAIRS; do
    for impl in $NATIVE; do run $impl $g $n $np $p $rep; done
    if [ $rep -le $REPS_MACRO ]; then for impl in $MACRO; do run $impl $g $n $np $p $rep; done; fi
  done; done
done; done; done
# 2. Grand cas (cube seulement).
if [ "$LARGE" = 1 ]; then
  for rep in $(seq $REPS); do for np in $NPS; do for p in $LPAIRS; do
    for impl in $NATIVE; do run $impl 1 $NL $np $p $rep; done
    if [ $rep -le $REPS_MACRO ] && [[ " $LNPS_MACRO " == *" $np "* ]] && [[ " $LPAIRS_MACRO " == *" $p "* ]]; then
      for impl in $MACRO; do run $impl 1 $NL $np $p $rep; done
    fi
  done; done; done
fi
echo "# duree totale $(( $(date +%s) - T0 )) s" >> "$OUT"

# Tableau de synthese : une ligne par (geom, n, couple, np), medianes sur les repetitions.
FMT="%-4s %3s %-4s %2s %8s %8s %3s | %8s %8s %6s | %8s %8s %8s %6s %6s | %8s %8s %8s %6s | %6s | %7s %7s %7s %7s | %7s %7s %7s | %7s %7s\n"
{
  echo
  echo "# SYNTHESE  medianes sur les repetitions ; temps en s (max sur les rangs), memoire en Mo (rang le plus charge)"
  echo "#  ndofS/ndofD = DDL du probleme global ; rep = repetitions natives (macro_ddm : REPS_MACRO)"
  echo "#  TRANSFERT PONCTUEL : vec = VecInterpolate (macro_ddm), dir = interpolateD direct (natif) ; g1 = vec / dir"
  echo "#  TRANSFERT REUTILISE, construction : mmat = MatCreate x2 + MatInterpolate (macro_ddm),"
  echo "#     plan = transferPlan, nmat = transferPlan + interpolateMat + constructor (natif)"
  echo "#     gB = mmat / plan ; gBm = mmat / nmat (matrice contre matrice)"
  echo "#  TRANSFERT REUTILISE, une application : Amac = P*u macro_ddm, Apl = rejeu du plan,"
  echo "#     Anat = P*u natif ; gA = Amac / Apl"
  echo "#  amort = dir / Apl : gain du plan natif sur un transfert direct"
  echo "#  pic_* = hausse du pic pendant l operation ; ret_* = memoire gardee (matrice, plan)"
  echo "#  np = 1 : macro_ddm se reduit a une interpolation sequentielle (macro_ddm.idp, mpiSize == 1)"
  printf "$FMT" geom n cpl np ndofS ndofD rep vec dir g1 mmat plan nmat gB gBm Amac Apl Anat gA amort \
         pic_vec pic_dir pic_mm pic_pl ret_mm ret_pl ret_nm errM errN
  LC_ALL=C awk -F';' -v fmt="$FMT" '
    function med(s,   a, n, i, j, t) { n = split(s, a, " "); if (!n) return ""
      for (i = 2; i <= n; ++i) { t = a[i] + 0; for (j = i - 1; j >= 1 && a[j] + 0 > t; --j) a[j+1] = a[j]; a[j+1] = t }
      return a[int((n + 1) / 2)] }
    /^RES;/ { k = $3 FS $4 FS $6 FS $5; if (!(k in key)) { key[k] = 1; ord[++nk] = k }
              i = $2; T[k,i] = T[k,i] " " $9; PI[k,i] = PI[k,i] " " $10; RE[k,i] = RE[k,i] " " $12
              AP[k,i] = AP[k,i] " " $15; if (!((k,i) in ER) || $14 + 0 > ER[k,i] + 0) ER[k,i] = $14
              cnt[k,i]++; nS[k] = $16; nD[k] = $17 }
    function r(a, b) { if (!(b > 0) || a == "") return "-"; return sprintf(a / b >= 10 ? "%.0f" : "%.2g", a / b) }
    function v(x, f) { return x == "" ? "-" : sprintf(f, x) }
    function mx(a, b) { return (a == "") ? b : ((b == "" || a + 0 > b + 0) ? a : b) }
    END {
      split("macro direct macromat plan natmat", im, " ")
      for (q = 1; q <= nk; ++q) { k = ord[q]; split(k, f, ";")
        for (z = 1; z <= 5; ++z) { i = im[z]
          t[i] = med(T[k,i]); pic[i] = med(PI[k,i]); ret[i] = med(RE[k,i]); ap[i] = med(AP[k,i]); err[i] = ER[k,i] }
        eM = mx(err["macro"], err["macromat"]); eN = mx(mx(err["direct"], err["plan"]), err["natmat"])
        printf fmt, f[1], f[2], f[3], f[4], nS[k], nD[k], cnt[k,"direct"] + 0,
          v(t["macro"], "%.3g"), v(t["direct"], "%.3g"), r(t["macro"], t["direct"]),
          v(t["macromat"], "%.3g"), v(t["plan"], "%.3g"), v(t["natmat"], "%.3g"),
          r(t["macromat"], t["plan"]), r(t["macromat"], t["natmat"]),
          v(ap["macromat"], "%.3g"), v(ap["plan"], "%.3g"), v(ap["natmat"], "%.3g"),
          r(ap["macromat"], ap["plan"]), r(t["direct"], ap["plan"]),
          v(pic["macro"], "%.1f"), v(pic["direct"], "%.1f"), v(pic["macromat"], "%.1f"), v(pic["plan"], "%.1f"),
          v(ret["macromat"], "%.1f"), v(ret["plan"], "%.1f"), v(ret["natmat"], "%.1f"),
          v(eM, "%.1e"), v(eN, "%.1e") }
    }' "$OUT" | sort -k1,1 -k2,2n -k3,3 -k4,4n
} > "$OUT.tmp" && cat "$OUT.tmp" >> "$OUT" && rm -f "$OUT.tmp"
sed -n '/^# SYNTHESE/,$p' "$OUT"
echo "resultats : $OUT"
fi
