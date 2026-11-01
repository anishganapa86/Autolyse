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
load figures/pymol/inputs/thp_diol_hydroxamate__anion_amiE.sdf, pose
load results/4m6g_product_on_amiE.pdb, subs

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
show sticks, pose or subs

color orange, pose and elem C
color green, subs and elem C
set stick_transparency, 0.4, subs
show spheres, rec and elem ZN
orient pose or subs
zoom pose or subs, 6
png figures/pymol/S4_substrate_overlay.png, width=2400, height=1800, dpi=600, ray=1
save figures/pymol/S4_substrate_overlay.pse
