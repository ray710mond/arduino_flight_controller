import json, math
from pathlib import Path
import numpy as np
import trimesh
import xml.etree.ElementTree as E
P=Path(__file__).parent
cfg=json.loads((P/'config/parameters.json').read_text())
parts=[]; rotors=[]
def add(name,xyz,rpy=(0,0,0),mass=None,size=None):
    parts.append(dict(name=name,xyz=xyz,rpy=rpy,mass=mass,size=size))
# CAD axes: +Y forward, -X left. Convert to ROS by yaw -90 deg.
add('frame',(0,0,0))
for i,a in enumerate([45,135,225,315]):
    t=math.radians(a); u=np.array([math.cos(t),math.sin(t),0]); pos=u*(56+33.5); pos[2]=-7
    add('arm',pos.tolist(),(0,0,a)); m=u*130; m[2]=1
    add('motor', (m+np.array([0,0,9])).tolist(),mass=cfg['motor_mass'],size=[28,28,18]); rotors.append((m+np.array([0,0,20])).tolist())
add('battery_tray',(0,0,-27.5)); add('magnetometer_boom',(0,-70.5,5)); add('buck_converter_mount',(36,0,-14),(0,0,90)) # corrected below: holes x=10,62
parts[-1]['rpy']=(0,0,0)
for y in [-49,49]: add('landing_skid',(0,y-5,-39),( -90,0,0))
# skid transform: local y=-39 maps z=+39; local z=5 maps y=+5
add('battery',(0,0,-12),mass=cfg['battery_mass'],size=[140,48,23])
add('uno',(-25,-5,24),mass=cfg['uno_mass'],size=[53,69,8]); add('esc',(36,0,19),mass=cfg['esc_mass'],size=[40,40,8]); add('imu',(0,36,17),mass=.003,size=[21,16,3]); add('mag',(0,-96,18),mass=.003,size=[26,18,3]); add('buck',(36,0,-10),mass=.008,size=[27,20,5]); add('hardware',(0,0,0),mass=cfg['hardware_mass'],size=[100,80,10])
R=trimesh.transformations.rotation_matrix(-math.pi/2,[0,0,1])
def tf(p):
    a=np.radians(p['rpy']); T=trimesh.transformations.euler_matrix(*a); T[:3,3]=p['xyz']; return R@T
def mesh(p):
    if p['size']: m=trimesh.creation.box(p['size'])
    else: m=trimesh.load(P/'meshes'/ (p['name']+'.stl'),force='mesh')
    m.apply_transform(tf(p)); m.apply_scale(.001); return m
meshes=[]; masses=[]; centers=[]; inertias=[]
for p in parts:
    m=mesh(p); mass=p['mass'] if p['mass'] is not None else abs(m.volume)*cfg['effective_print_density']; meshes.append(m); masses.append(mass); centers.append(m.center_mass); inertias.append(m.moment_inertia*(mass/abs(m.volume)))
M=sum(masses); C=np.average(centers,axis=0,weights=masses); J=sum((j+w*((d:=c-C)@d*np.eye(3)-np.outer(d,d)) for j,w,c in zip(inertias,masses,centers)),np.zeros((3,3)))
assert np.all(np.linalg.eigvalsh(J)>0)
fmt=lambda a:' '.join(f'{v:.9g}' for v in a)
root=E.Element('robot',name='modular_quad')
palette = {
    'white': '0.96 0.97 1 1',
    'slate': '0.43 0.52 0.63 1',
    'graphite': '0.11 0.14 0.19 1',
    'silver': '0.72 0.77 0.83 1',
    'blue': '0.08 0.42 0.85 1',
    'green': '0.06 0.68 0.42 1',
    'gold': '1 0.73 0.12 1',
    'orange': '1 0.36 0.06 1',
    'cyan': '0.08 0.81 0.97 1',
}
finishes = {
    'frame': 'white', 'arm': 'white', 'motor': 'graphite',
    'battery_tray': 'slate', 'landing_skid': 'slate',
    'magnetometer_boom': 'silver', 'buck_converter_mount': 'silver',
    'battery': 'graphite', 'uno': 'blue', 'esc': 'green',
    'imu': 'gold', 'mag': 'gold', 'buck': 'blue',
}
for color, rgba in palette.items():
    E.SubElement(E.SubElement(root, 'material', name=color), 'color', rgba=rgba)
base=E.SubElement(root,'link',name='base_link')
def inert(link,m,c,j):
    e=E.SubElement(link,'inertial'); E.SubElement(e,'origin',xyz=fmt(c),rpy='0 0 0'); E.SubElement(e,'mass',value=str(m)); E.SubElement(e,'inertia',**{k:str(j[i,l]) for k,i,l in [('ixx',0,0),('ixy',0,1),('ixz',0,2),('iyy',1,1),('iyz',1,2),('izz',2,2)]})
inert(base,M,C,J)
scad=['// Reconstructed assembly, millimeters; original meshes unchanged.','rotate([0,0,-90]) {']
for p in parts:
    if p["name"] == "hardware": continue
    T=tf(p); xyz=T[:3,3]/1000; rpy=trimesh.transformations.euler_from_matrix(T); v=E.SubElement(base,'visual'); E.SubElement(v,'origin',xyz=fmt(xyz),rpy=fmt(rpy)); g=E.SubElement(v,'geometry');
    if p['size']: E.SubElement(g,'box',size=fmt(np.array(p['size'])/1000)); shape=f'cube({p["size"]},center=true);'
    else: E.SubElement(g,'mesh',filename='package://drone_description/meshes/'+p['name']+'.stl',scale='.001 .001 .001'); shape=f'import("../meshes/{p["name"]}.stl");'
    E.SubElement(v, 'material', name=finishes[p['name']])
    scad.append(f'translate({p["xyz"]}) rotate({list(p["rpy"])}) {shape}')
    if p['name'] in ['frame','arm','landing_skid','battery_tray','battery']:
        # Exact mesh collision for structural parts initially; no propeller collision.
        import copy
        c=E.SubElement(base,'collision'); c.extend([copy.deepcopy(v.find('origin')),copy.deepcopy(g)])
for i,pos in enumerate(rotors):
    xyz=(R[:3,:3]@pos)/1000; name=f'rotor_{i}'; l=E.SubElement(root,'link',name=name); d=cfg['prop_diameter']; m=cfg['prop_mass']; iz=m*d*d/12; inert(l,m,[0,0,0],np.diag([iz/2,iz/2,iz]));
    for a in [0,120,240]:
        t=math.radians(a); v=E.SubElement(l,'visual'); E.SubElement(v,'origin',xyz=fmt([d/4*math.cos(t),d/4*math.sin(t),0]),rpy=fmt([0,0,t])); E.SubElement(E.SubElement(v,'geometry'),'box',size=fmt([d/2,.014,.002]));
        E.SubElement(v, 'material', name='orange' if xyz[0] > 0 else 'cyan')
    j=E.SubElement(root,'joint',name=name+'_joint',type='continuous'); E.SubElement(j,'parent',link='base_link'); E.SubElement(j,'child',link=name); E.SubElement(j,'origin',xyz=fmt(xyz),rpy='0 0 0'); E.SubElement(j,'axis',xyz='0 0 1');
    scad.append(f'translate({pos}) for(a=[0,120,240]) rotate([0,0,a]) translate([{d*250},0,0]) cube([{d*500},14,2],center=true);')
for name,pos in [('imu_link',[0,36,17]),('magnetometer_link',[0,-96,18])]:
    E.SubElement(root,'link',name=name); j=E.SubElement(root,'joint',name=name+'_joint',type='fixed'); E.SubElement(j,'parent',link='base_link'); E.SubElement(j,'child',link=name); E.SubElement(j,'origin',xyz=fmt(R[:3,:3]@pos/1000),rpy='0 0 0')
scad.append('}'); (P/'cad/assembly.scad').write_text('\n'.join(scad)); E.indent(root); E.ElementTree(root).write(P/'urdf/drone.urdf',encoding='utf-8',xml_declaration=True)
(P/'config/generated_mass.json').write_text(json.dumps(dict(base_mass=M,total_mass=M+4*cfg['prop_mass'],com=C.tolist(),inertia=J.tolist()),indent=2)); print(M,C,J)
