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
load structures/rec_primary_nowat_h.pdb, rec
load figures/pymol/inputs/thp_diol_hydroxamate__neutral_amiE.sdf, neu
load figures/pymol/inputs/thp_diol_hydroxamate__anion_amiE.sdf, ani

hide everything
show cartoon, rec
color grey80, rec
set cartoon_transparency, 0.55, rec
show spheres, rec and elem ZN
color purple, rec and elem ZN
select site, rec and resi 60+165+177+179+119 and not (name C+N+O)
show sticks, site
color palecyan, site and elem C
util.cnc("site and not elem C")
show sticks, neu or ani

color grey50, neu and elem C
color orange, ani and elem C
set stick_transparency, 0.35, neu
distance d_neu, neu and (elem O+N+S), rec and elem ZN, 3.6, mode=0
distance d_ani, ani and (elem O+N+S), rec and elem ZN, 3.6, mode=0
set_color oi_vermillion, [0.835, 0.369, 0.000]
color grey40, d_neu
color oi_vermillion, d_ani
orient ani
zoom ani, 5
png figures/pymol/S2_protonation_overlay.png, width=2400, height=1800, dpi=600, ray=1
save figures/pymol/S2_protonation_overlay.pse
