reinitialize
set ray_opaque_background, 1
bg_color white
set antialias, 2
set ray_shadows, 0
set ray_trace_mode, 0
set cartoon_transparency, 0.55
set surface_quality, 1
set dash_width, 2.5
set dash_gap, 0.3
set dash_color, black
set label_size, 16
set label_color, black
set label_distance_digits, 2
set sphere_scale, 0.42, elem ZN
set stick_radius, 0.13
set valence, 0

load structures/rec_primary_nowat_h.pdb, recA
load figures/pymol/inputs/thp_diol_hydroxamate__anion_amiE.sdf, poseA
load benchmark/qpct_dekois/receptor_clean.pdb, recB
load figures/pymol/inputs/thp_diol_hydroxamate__anion_qpct_dekois.sdf, poseB
hide everything
set grid_mode, 1
set grid_slot, 1, recA
set grid_slot, 1, poseA
set grid_slot, 2, recB
set grid_slot, 2, poseB
show cartoon, recA or recB
color grey80, recA or recB
show spheres, (recA or recB) and elem ZN
color purple, (recA or recB) and elem ZN
show sticks, poseA or poseB
color orange, poseA and elem C
color skyblue, poseB and elem C
util.cnc("(poseA or poseB) and not elem C")
distance dA, poseA and (elem O+N+S), recA and elem ZN, 3.6, mode=0
distance dB, poseB and (elem O+N+S), recB and elem ZN, 3.6, mode=0
orient poseA or poseB
zoom poseA or poseB, 5
png figures/pymol/S3_margin_comparison.png, width=3000, height=1500, dpi=600, ray=1
save figures/pymol/S3_margin_comparison.pse
