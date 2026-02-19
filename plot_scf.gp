# plot_scf.gp - Sample gnuplot script for SCF data visualization
#
# Usage: gnuplot plot_scf.gp
# Or interactively: gnuplot> load 'plot_scf.gp'
#
# Column reference:
#  1: SCF_block    2: iter       3: global_iter   4: CG_time
#  5: Ef(eV)       6: dvE        7: dvE_diff      8: dv_ave
#  9: drho_tot    10: err_ug    11: Ewald         12: Alpha
# 13: E_extV      14: E_NSC     15: E[-rho*V_Hxc] 16: E_Hxc
# 17: -TS         18: E_tot     19: E_ion         20: E_coul
# 21: E_xc        22: Ewald+Hart+ion  23: v0      24: SCF_wall_time

datafile = "scf_data.log"

set terminal pngcairo size 1200,800 enhanced font 'Arial,12'

# --- Plot 1: Total energy convergence ---
set output "etot_convergence.png"
set title "Total Energy Convergence"
set xlabel "Global Iteration"
set ylabel "E_{tot} (eV)"
set grid
plot datafile using 3:18 with linespoints pt 7 ps 0.8 lw 1.5 title "E_{tot}"

# --- Plot 2: SCF convergence indicators ---
set output "scf_convergence.png"
set title "SCF Convergence"
set xlabel "Global Iteration"
set ylabel "Value"
set logscale y
set grid
plot datafile using 3:(abs($9))  with linespoints pt 7 ps 0.6 lw 1.2 title "drho_{tot}", \
     datafile using 3:(abs($10)) with linespoints pt 5 ps 0.6 lw 1.2 title "err(ug)", \
     datafile using 3:(abs($8))  with linespoints pt 9 ps 0.6 lw 1.2 title "dv_{ave}"
unset logscale y

# --- Plot 3: Fermi energy ---
set output "ef_convergence.png"
set title "Fermi Energy"
set xlabel "Global Iteration"
set ylabel "E_f (eV)"
set grid
plot datafile using 3:5 with linespoints pt 7 ps 0.8 lw 1.5 title "E_f"

# --- Plot 4: Energy decomposition ---
set output "energy_decomposition.png"
set title "Energy Components"
set xlabel "Global Iteration"
set ylabel "Energy (eV)"
set grid
plot datafile using 3:11 with linespoints lw 1.2 title "Ewald", \
     datafile using 3:14 with linespoints lw 1.2 title "E_{NSC}", \
     datafile using 3:16 with linespoints lw 1.2 title "E_{Hxc}", \
     datafile using 3:15 with linespoints lw 1.2 title "E[-rho*V_{Hxc}]"

print "Plots saved: etot_convergence.png, scf_convergence.png, ef_convergence.png, energy_decomposition.png"
