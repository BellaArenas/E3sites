import os, sys, json
print(sys.path)
import pymol


json_f = sys.argv[1]
params = json.load(open(json_f))
pdb = params['pdb']
outfile = params['outfile']

    
bg_color = 'grey90'
sphere_color1 = 'yellow'
sphere_color2 = 'cyan'

cmd.load(pdb)
cmd.show("lines")
cmd.hide("everything", "sol.")
cmd.hide("everything", "h. and (not r. XYZ)")
cmd.color(bg_color)
cmd.color("atomic", "(not elem C)")


cmd.select("prot", "polymer.protein")

if 'sitemap' in params:
    for i in range(len(params['sitemap'])):
        name = f'sitemap{i+1}'
        selection = f'r. vpt and i. {params["sitemap"][i]}'
        cmd.select(name, selection)

if 'arocage' in params:
    for i in range(len(params['arocage'])):
        name = f'arocage{i+1}'
        if params['arocage'][i] == "":
            continue
        selection = params['arocage'][i].replace(',', '+')
        cmd.select(name, f'prot and (i. {selection})')
        cmd.color("yellow", f'{name} and (elem C)')
        cmd.show("sticks", name)

cmd.color("purple", 'r. vpt')
cmd.hide("everything", 'r. vpt')
cmd.show("spheres", 'r. vpt')
cmd.set("sphere_scale", 0.4, 'r. vpt')


if 'domain_name' in params:
    for i in range(len(params['domain_name'])):
        name = f'dom {i+1} ' + params['domain_name'][i]
        selection = f'prot and i. {params["domain_range"][i].replace(",", "+")}'
        cmd.select(name, selection)

cmd.select("masif_points", 'r. XYZ')
cmd.spectrum("b", "blue_white_red", "masif_points", minimum=0, maximum=100)
cmd.extract("masif", "masif_points")
cmd.delete("masif_points")
    # 
    
cmd.save(outfile)
