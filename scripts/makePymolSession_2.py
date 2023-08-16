import os, sys, json
print(sys.path)
import pymol
print(pymol.__file__)


json_f = sys.argv[1]
params = json.load(open(json_f))
pdb = params['pdb']
outfile = params['outfile']

    
bg_color = 'grey90'
sphere_color1 = 'yellow'
sphere_color2 = 'cyan'

pymol.cmd.load(pdb)
pymol.cmd.show("lines")
pymol.cmd.hide("everything", "sol.")
pymol.cmd.hide("everything", "h. and (not r. XYZ)")
pymol.cmd.color(bg_color)
pymol.cmd.color("atomic", "(not elem C)")


pymol.cmd.select("prot", "polymer.protein")

if 'arocage' in params:
    for i in range(len(params['arocage'])):
        name = f'arocage{i+1}'
        selection = params['arocage'][i].replace(',', '+')
        pymol.cmd.select(name, f'prot and (i. {selection})')
        pymol.cmd.color("yellow", f'{name} and (elem C)')
        pymol.cmd.show("spheres", name)

    
if 'sitemap' in params:
    for i in range(len(params['sitemap'])):
        name = f'sitemap{i+1}'
        selection = f'r. vpt and i. {params["sitemap"][i]}'
        pymol.cmd.select(name, selection)

pymol.cmd.color("purple", 'r. vpt')
pymol.cmd.hide("everything", 'r. vpt')
pymol.cmd.show("spheres", 'r. vpt')
pymol.cmd.set("sphere_scale", 0.4, 'r. vpt')


if 'domain_name' in params:
    for i in range(len(params['domain_name'])):
        name = f'dom {i+1} ' + params['domain_name'][i]
        selection = f'prot and i. {params["domain_range"][i].replace(",", "+")}'
        pymol.cmd.select(name, selection)

pymol.cmd.select("masif_points", 'r. XYZ')
pymol.cmd.spectrum("b", "blue_white_red", "masif_points", minimum=0, maximum=100)
pymol.cmd.extract("masif", "masif_points")
pymol.cmd.delete("masif_points")
    # 
    
pymol.cmd.save(outfile)