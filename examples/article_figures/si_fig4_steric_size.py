"""Supp. Fig. S4a-b: labelling efficiency and probe steric hindrance.

Clathrin coat (PDB 1XI5) labelled at the heavy-chain sequence EQATETQ with
the Antibody template (1HZH; DoL 4, paratope 10 Å from the epitope), random
seed 24. Only the labelled particles are drawn (target sites and
fluorophores); no image is simulated.

a) Labelling efficiency 0.2, 0.4, 0.6, 0.8 and 1, with the steric
   hindrance of the template ("estimate", see b).
   Output: si_fig4a_LabellingEfficiency.pdf
b) Labelling efficiency 1 with a steric hindrance (minimum distance between
   labelled epitopes) of 0, 66.7, 133.3 and 200 Å, and "estimate": the
   largest dimension of the probe model, i.e. the largest distance between
   the atoms of the probe model (workflows.estimate_probe_size). Panel
   titles give the value used, in Å.
   Output: si_fig4b_ProbeHindrance.pdf

Outputs are written to the VLab4Mic output directory. Needs IPython, which
is used only to hide the build messages.

Run:     python si_fig4_steric_size.py
Cost:    light (labelled particles only).
"""

import matplotlib.pyplot as plt
from vlab4mic import experiments
import numpy as np
from IPython.utils import io


import os
random_seed=24

probe_parameters = dict(
    probe_template="Antibody",
    probe_target_type="Sequence",
    probe_target_value="EQATETQ",
    probe_DoL=4,
    probe_distance_to_epitope=10,
)
strcture = "1XI5"

images , noiseless_,  experiment = experiments.image_vsample(
    structure=strcture,
    **probe_parameters,
    clear_experiment=True,
    run_simulation=False,
    random_seed=random_seed
)

fig = plt.figure(figsize=[20,10])
total = 5
for n, efficiency in enumerate(np.linspace(start=0.2, stop=1, num=total)):
    ax = fig.add_subplot(1, total, n+1, projection="3d")
    with io.capture_output() as captured:
        experiment.remove_probes()
        experiment.add_probe(
            **probe_parameters,
            labelling_efficiency=efficiency)
        experiment.build(modules = ["particle",])
    experiment.particle.gen_axis_plot(axis_object=ax, emitter_plotsize=10, with_sources=True)
    title = strcture + "\n" + probe_parameters["probe_template"]
    title += " \n  Labelling Efficiency: " + str(efficiency)[0:4]
    ax.set_title(title)

filename = os.path.join(experiment.output_directory, 'si_fig4a_LabellingEfficiency.pdf')
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()


fig = plt.figure(figsize=[20,10])
total = 5
emitter_plotsize = 10
labelling_efficiency = 1
for n, hindrance in enumerate(np.linspace(start=0, stop=200, num=total-1)):
    ax = fig.add_subplot(1, total, n+1, projection="3d")
    with io.capture_output() as captured:
        experiment.remove_probes()
        experiment.add_probe(
            **probe_parameters,
            labelling_efficiency=labelling_efficiency,
            probe_steric_hindrance=hindrance)
        experiment.build(modules = ["particle",])
    experiment.particle.gen_axis_plot(axis_object=ax, emitter_plotsize=emitter_plotsize, with_sources=True)
    title = strcture + "\n" + probe_parameters["probe_template"]
    title += " \n  Labelling Efficiency: " + str(labelling_efficiency)[0:4]
    title += " \n  Probe Steric Hindrance (A): " + str(experiment.particle.labels["Antibody"]["minimal_distance"])[0:4]
    ax.set_title(title)
### Estimate from size
ax = fig.add_subplot(1, total, total, projection="3d")
with io.capture_output() as captured:
    experiment.remove_probes()
    experiment.add_probe(
       **probe_parameters,
        labelling_efficiency=labelling_efficiency,
        probe_steric_hindrance="estimate")
    experiment.build(modules = ["particle",])
experiment.particle.gen_axis_plot(axis_object=ax, emitter_plotsize=emitter_plotsize, with_sources=True)
title = title = strcture + "\n" + probe_parameters["probe_template"]
title += " \n  Labelling Efficiency: " + str(labelling_efficiency)[0:4]
title += " \n  Estimated Steric Hindrance (A): " + str(experiment.particle.labels["Antibody"]["minimal_distance"])[0:6]
ax.set_title(title)

filename = os.path.join(experiment.output_directory, 'si_fig4b_ProbeHindrance.pdf')
fig.savefig(filename, dpi=300, bbox_inches='tight')
plt.close()