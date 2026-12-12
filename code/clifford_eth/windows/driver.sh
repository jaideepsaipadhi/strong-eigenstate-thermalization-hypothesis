c=$1; rho=$2; b=$((4*rho)); [ $b -lt 4 ] && b=4
P=$(CIRC=$c BOX=$b timeout 120 python3 quotp.py 2>/dev/null | grep -o "period on V_inv [0-9]*" | awk '{print $4}')
dinv=$(CIRC=$c BOX=$b timeout 120 python3 quotp.py 2>/dev/null | grep -o "dim V_inv [0-9]*" | awk '{print $3}')
CIRC=$c BOX=$b timeout 60 python3 linbe.py >/dev/null 2>&1
be=$(CIRC=$c BOX=$b timeout 120 python3 linbe4.py 2>/dev/null | grep -o "=> .*")
pump=$(CIRC=$c BOX=$b PERIODS=$P,$((2*P)) timeout 200 python3 pump6p.py 2>/dev/null | grep "^{")
echo "$c rho=$rho box=$b dimVinv=$dinv P=$P | BE: $be | pump: $pump"
