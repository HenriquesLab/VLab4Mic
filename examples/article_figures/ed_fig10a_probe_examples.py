"""Extended Data Fig. 10a: probe models.

Builds four probe templates and draws each one as its atomic model (grey,
translucent) with its fluorophore sites (purple, #984ea3): Nanobody (7MFV,
DoL 2), Antibody (1HZH, DoL 4), GFP (6YLQ) and GFP_w_nanobody (6XZF,
DoL 2). For the nanobody, antibody and GFP-nanobody, the drawn fluorophores
are a fixed set of conjugation sites (exact_dol), as many as the degree of
labelling; for GFP all emitter sites are drawn. The probes are built with
generate_virtual_sample on its default structure (1XI5), which is not
drawn (random seed 24). Axes are hidden and no scale bars are drawn; they
are added when the figure is assembled. The panel in the article shows the
antibody, nanobody and GFP only; the GFP_w_nanobody drawing is not used.

Run:     python ed_fig10a_probe_examples.py
Cost:    light (probe models only; no image is simulated).
Output, in the VLab4Mic output directory: <date>ed_fig10a_probe_examples.png
"""

from vlab4mic import experiments
import matplotlib.pyplot as plt
import os
random_seed=24

probe1 = {
    "probe_template" : "Nanobody",
    "probe_name" : "Nanobody",
    "probe_DoL": 2 
}
probe2 = {
    "probe_template":"Antibody",
    "probe_name" : "Antibody",
    "probe_DoL": 4
}
probe3 = {
    "probe_template" : "GFP",
    "probe_name" : "GFP",
    "probe_DoL": None
}
probe4 = {
    "probe_template" : "GFP_w_nanobody",
    "probe_name" : "GFP_w_nanobody",
    "probe_DoL": 2 
}

vsample, my_experiment = experiments.generate_virtual_sample(
    probe_list=[probe1, probe2, probe3, probe4],
    clear_experiment=True,
    random_seed=random_seed
)
target_colour="#984ea3"
target_marker= "o"
plotting_parameters = dict(
    Nanobody = {
        "emitter_plotsize": 300,
        "emitter_plotcolour": target_colour,
        "emitter_plotmarker": target_marker,
        "atoms_plotsize":70,
        "atoms_fraction":1,
        "atoms_plotalpha" : 0.1,
        "central_axis_length": 100,
        "central_axis": False,
        "view_init":[0,0,0],
        "use_dol":True,
        "exact_dol":[0,1],
        "xlims": [-20, 20],
        "ylims":[-20, 20],
        "zlims":[-20, 20],
    },
    Antibody = {
        "emitter_plotsize": 200,
        "emitter_plotcolour": target_colour,
        "emitter_plotmarker": target_marker,
        "atoms_plotsize" : 70,
        "atoms_fraction":1,
        "atoms_plotalpha" : 0.01,
        "central_axis_length" :100,
        "central_axis" : False,
        "view_init":[-20,40,0],
        "use_dol":True,
        "exact_dol":[20, 30, 10, 23],
        "xlims": [-100, 100],
        "ylims":[-100, 100],
        "zlims":[-50, 50],
    },
    GFP = {
        "emitter_plotsize" : 300,
        "emitter_plotcolour": target_colour,
        "emitter_plotmarker": target_marker,
        "atoms_plotsize" : 70,
        "atoms_fraction":1,
        "atoms_plotalpha" : 0.1,
        "central_axis_length" : 100,
        "central_axis" : False,
        "view_init":[20,60,0],
        "use_dol":False,
        #"exact_dol":[0,1],
         "xlims": [-20, 20],
        "ylims":[-20, 20],
        "zlims":[-20, 20],
    },
    GFP_w_nanobody = {
        "emitter_plotsize" : 300,
        "emitter_plotcolour": target_colour,
        "emitter_plotmarker": target_marker,
        "atoms_plotsize" : 70,
        "atoms_fraction":1,
        "atoms_plotalpha" : 0.03,
        "central_axis_length" : 100,
        "central_axis" : False,
        "view_init":[20,90,30],
        "use_dol":True,
        "exact_dol":[0,1],
        "xlims": [-20, 20],
        "ylims":[-20, 20],
        "zlims":[-20, 20],
    }
)

fig = plt.figure(figsize=[30,20])
nprobes = len(list(plotting_parameters.keys()))
for i, probename in enumerate(plotting_parameters):
    ax = fig.add_subplot(1, nprobes, i+1, projection="3d")
    print(i, probename)
    my_experiment.particle.show_probe(
        axis_object=ax,
        probe_name=probename,
        with_structural_atoms=True,
        **plotting_parameters[probename],
        axesoff=True,)
plt.tight_layout()

filename = my_experiment.date_as_string + 'ed_fig10a_probe_examples.png'
filename2 = os.path.join(my_experiment.output_directory, filename)
fig.savefig(filename2,dpi=300, bbox_inches='tight')