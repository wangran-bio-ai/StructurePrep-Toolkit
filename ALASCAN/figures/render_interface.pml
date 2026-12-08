# render_interface.pml
# 用法：
#   1) 把 complex_clean.pdb（15 原子 BTN 的复合物）放到本脚本同目录，或改下面的 load 路径
#   2) PyMOL -> File -> Run Script... 选择本文件；或命令行：pymol render_interface.pml
# 产出：interface_map.png（1600x1200，300 dpi）

load complex_clean.pdb, complex
hide everything
bg_color white
set ray_opaque_background, off

# 受体
show cartoon, chain A
color grey70, chain A
set cartoon_transparency, 0.25, chain A

# 配体：BTN + Lys12
select btn, resn BTN
show sticks, btn
color yellow, btn
select lys12, chain C and resi 12
show sticks, lys12
color magenta, lys12

# 界面残基按四信号着色
select edge,   chain A and resi 228+230
select cavity, chain A and resi 281+283
select polar,  chain A and resi 259+261+284
select charge, chain A and resi 279+280
select pipi,   chain A and resi 262+282+285

show sticks, edge or cavity or polar or charge or pipi
color blue,   edge
color green,  cavity
color orange, polar
color red,    charge
color yellow, pipi

# 残基编号标签
label edge or cavity or polar or charge or pipi, resi
set label_size, 16
set label_color, black
set label_position, (0, 2, 0)

# 关键距离
distance d_228_280, chain A and resi 228 and name OD2, chain A and resi 280 and name NH2
distance d_261_nz,  chain A and resi 261 and name OG,  chain C and resi 12 and name NZ
distance d_282_o12, chain A and resi 282 and name CZ2, resn BTN and name O12
distance d_280_o3,  chain A and resi 280 and name NH2, resn BTN and name O3
color black, d_228_280
color black, d_261_nz
color black, d_282_o12
color black, d_280_o3
hide labels, d_*

# 视角与出图
orient btn
zoom btn, 10
set ray_shadows, 0
ray 1600, 1200
png interface_map.png, dpi=300
