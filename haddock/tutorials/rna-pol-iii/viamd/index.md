---
layout: page
title: "Integrative modelling of the apo RNA-Polymerase-III complex from MS cross-linking and cryo-EM data (VIAMD adaptation)"
excerpt: "A tutorial demonstrating the use of MS crosslinks and low resolution cryo-EM data to build a complex molecular machine, with all local analysis done in VIAMD."
tags: [MS, Cross-links, cryo-EM, Interaction, HADDOCK, DISVIS, PowerFit, RNA Polymerase, VIAMD, Visualisation]
image:
  feature: pages/banner_education-thin.jpg
---

This tutorial consists of the following sections:

* table of contents
{:toc}

This tutorial was last updated on 25-11-2026. <br>

<hr>

> **About this VIAMD workflow**
>
> This is the **VIAMD** workflow for the RNA Pol III integrative modelling tutorial. It follows the same scientific
> path, questions and concepts as the original, but **all local structural analysis and visualisation are performed in
> VIAMD's built-in "Haddock" tool** (opening structures, colouring by chain, revealing the structure inside the density,
> measuring cross-link distances, counting clashes, fitting into the map, superposing models and saving combined models).
>
> The **web-server steps stay exactly as they are**: running **DisVis**, **PowerFit** and the **HADDOCK2.4**
> docking/refinement jobs are external services that VIAMD does not replace. The PowerFit per-solution scores
> (cross-correlation, Fisher z-score and relative z-score) are **read** from the PowerFit output (`solutions.out`) in
> VIAMD's PowerFit tab; they are **not** computed by VIAMD.
>
> **A note on numbers.** This tutorial is written as a **pure VIAMD workflow** and describes what you *observe* in
> VIAMD qualitatively (e.g. *the Map correlation improves after Apply best fit*, *the number of clashes drops markedly
> after refinement*). Pure geometric measurements (cross-link CB–CB distances) are tool-independent, so the
> satisfied/violated conclusions hold as stated, and the HADDOCK-derived numbers (cluster sizes, HADDOCK scores) are
> read from the run and match the original exactly. VIAMD's **map correlation** (correlation against a map simulated
> from the atoms at the chosen resolution, heavy atoms weighted by atomic number) is its own metric and is read
> qualitatively. VIAMD's **clash counts** use the same criterion as ChimeraX (van der Waals overlap ≥ 0.6 Å, with a
> 0.4 Å hydrogen-bond allowance applied to acceptor–acceptor **and** acceptor–donor-hydrogen pairs, so hydrogen bonds
> and salt bridges at an interface are **not** counted as clashes). With that criterion VIAMD's clash counts agree
> closely with the ChimeraX values reported in the original tutorial:
>
> | Stage (core A vs C82+C34wHTH3 B,E) | VIAMD | ChimeraX (original) |
> |---|---|---|
> | Raw PowerFit fits, combined | ~1360 | 1370 |
> | After fitting both bodies into the map | ~435 | ~440 |
> | HADDOCK CG-refined model | ~1 | 2 |
> | HADDOCK water-refined model | 0 | 0 |
>
> The large counts match to within a fraction of a percent, and both refined models come out essentially clash-free —
> the residual contacts an earlier clash definition would have reported are the interface hydrogen bonds and salt
> bridges formed during refinement, which the hydrogen-bond allowance correctly excludes.

<hr>
## Introduction

This tutorial will demonstrate the use of our DISVIS, POWERFIT and HADDOCK web servers for predicting the structure of a large biomolecular assembly from MS cross-linking data and low resolution cryo-EM data.
The case we will be investigating is the apo form of the <em>Saccharomyces cerevisiae</em> RNA Polymerase-III (Pol III). Pol III is a 17-subunit enzyme that transcribes tRNA genes. Its architecture can be subdivided into a core, stalk, heterodimer of C53 and C37, and heterotrimer of C82, C34, and C31 subunits.
<ul>
<figure align="center">
  <img src="/education/HADDOCK24/RNA-Pol-III/Pol-III-architecture.png">
</figure>
<b>Figure 1:</b> Pol III subunits are shown as rectangular bars except for C160 and C128, which are shown as ovals for the sake of clarity. Inter-links are shown as lines connecting the protein bars, while intra-links are shown as curves. Inter-links to C31 are colored yellow, to C34 - gold, to C37 – violet, to C53 - cyan. The remaining inter-links are colored gray. Domains of C82 and C34 discussed in this work are explicitely represented. Regions missing in crystal structures or homology models are colored in black. The figure was created with xiNET. Figure reproduced from <a href="https://www.nature.com/articles/nmeth.3838" target="_blank">Ferber et al, 2016</a>.
<br>
<br>
</ul>

During this tutorial, we pretend that the structure of the Pol III core (14 subunits) is known. Therefore, we will focus on modeling the positioning of the C82/C34/C31 heterotrimer subunits relatively to the others (which we will treat as the core of Pol III). The structure of Pol III core is quite well characterized, with multiple cryo-EM structures of Pol III published.

We will be making use of i) our [DISVIS server](https://wenmr.science.uu.nl/disvis/){:target="_blank"} to analyse the cross-links and detect possible false positives and ii) of the new [HADDOCK2.4 webserver](https://wenmr.science.uu.nl/haddock2.4){:target="_blank"} to setup docking runs, using the coarse-graining option to speed up the calculations (especially needed due to the large size of the system). 
We will then use our [PowerFit server][link-powerfit-web]{:target="_blank"} to fit the largest components of the complex into the 9Å cryo-EM map and then use those as a starting point for the modelling of the remaining components.
All **local analysis and visualisation** (inspecting structures, measuring cross-links, counting clashes, refining the fit into the map, comparing and saving models) is done with **VIAMD's Haddock tool**.

{% include paper_citation.html key="haddock24" %}

Throughout the tutorial, colored text will be used to refer to questions or
instructions, and/or VIAMD actions in the Haddock tool.

<a class="prompt prompt-question">This is a question prompt: try answering it!</a>
<a class="prompt prompt-info">This is an instruction prompt: follow it!</a>
<a class="prompt prompt-viamd">This is a VIAMD prompt: perform this action in VIAMD's Haddock tool!</a>
<a class="prompt prompt-linux">This is a Linux prompt: insert the commands in the terminal!</a>


<hr>
## Setup/Requirements


In order to follow this tutorial you will need a **web browser**, a **text editor**, and **[VIAMD](https://github.com/scanberg/viamd){:target="_blank"}**
(freely available and open-source) to visualize and analyse the input and output data.
VIAMD provides a dedicated **Haddock tool** (two dockable windows, *Haddock Setup* and *Haddock Analysis*, reached from
the **Analysis → Haddock** menu) that we will use throughout for all local structural analysis and visualisation.
We used our [**pdb-tools**](https://github.com/haddocking/pdb-tools){:target="_blank"} to pre-process PDB files for HADDOCK, 
renumbering the core domains to avoid overlap in their residue numbering.
Ready to dock models are provided as part of the material for this tutorial. 
The required data to run this tutorial should be downloaded from [**here**](https://surfdrive.surf.nl/s/BWxK2Ne8kJAzDjD){:target="_blank"}.
Once downloaded, make sure to unpack/unzip the archive (for Windows system you can install the [7-zip](https://www.7-zip.org){:target="_blank"} software if needed to unpack tar archives).

Also, if not provided with special workshop credentials to use the HADDOCK portal, make sure to register in order to be able to submit jobs. Use for this the following registration page: [https://wenmr.science.uu.nl/registration](https://wenmr.science.uu.nl/registration){:target="_blank"}.

> **Opening the VIAMD Haddock tool.** From the VIAMD menu bar choose **Analysis → Haddock → Setup** and
> **Analysis → Haddock → Analysis** to open the two dockable windows *Haddock Setup* and *Haddock Analysis*.
> (Dropping a restraint `.tbl` file on the viewport also opens both windows automatically.) You can drag one window by its
> title bar onto the other to dock them side by side. To load a molecular structure into the 3D viewport, simply
> **drag-and-drop a `.pdb` onto the viewport**, use the **Show** button next to a model file in *Haddock Setup*, or click a
> model's row in the Models table of *Haddock Analysis*. Dropping a `.pdb` replaces the system currently shown.

<hr><hr>
## HADDOCK general concepts

HADDOCK (see [https://www.bonvinlab.org/software/haddock2.4](https://www.bonvinlab.org/software/haddock2.4){:target="_blank"}) is a collection of python scripts derived from ARIA ([https://aria.pasteur.fr](https://aria.pasteur.fr){:target="_blank"}) that harness the
power of CNS (Crystallography and NMR System, [http://cns-online.org/v1.3/](http://cns-online.org/v1.3/){:target="_blank"}) for structure
calculation of molecular complexes. What distinguishes HADDOCK from other docking software is its ability, inherited
from CNS, to incorporate experimental data as restraints and use these to guide the docking process alongside
traditional energetics and shape complementarity. Moreover, the intimate coupling with CNS endows HADDOCK with the
ability to actually produce models of sufficient quality to be archived in the Protein Data Bank.

A central aspect to HADDOCK is the definition of Ambiguous Interaction Restraints or AIRs. These allow the translation
of raw data such as NMR chemical shift perturbation or mutagenesis experiments into distance restraints that are
incorporated in the energy function used in the calculations. AIRs are defined through a list of residues that fall
under two categories: active and passive. Generally, active residues are those of central importance for the
interaction, such as residues whose knockouts abolish the interaction or those where the chemical shift perturbation is
higher. Throughout the simulation, these active residues are restrained to be part of the interface, if possible,
otherwise incurring in a scoring penalty. Passive residues are those that contribute to the interaction, but are of less importance. If such a residue does not belong in the interface there is no scoring penalty. Hence, a
careful selection of the active and passive residues is critical for the success of the docking.

The docking protocol of HADDOCK was designed so that the molecules experience varying degrees of flexibility and
different chemical environments, and it can be divided in three different stages, each with a defined goal and
characteristics:

* **1. Randomization of orientations and rigid-body minimization (it0)** <BR>
In this initial stage, the interacting partners are treated as rigid bodies, meaning that all geometrical parameters
such as bonds lengths, bond angles, and dihedral angles are frozen. The partners are separated in space and rotated
randomly about their centers of mass. This is followed by a rigid body energy minimization step, where the partners are
allowed to rotate and translate to optimize the interaction.
The role of AIRs in this stage is of particular importance. Since they are included in the energy function being
minimized, the resulting complexes will be biased towards them. For example, defining a very strict set of AIRs leads
to a very narrow sampling of the conformational space, meaning that the generated poses will be very similar.
Conversely, very sparse restraints (e.g. the entire surface of a partner) will result in very different solutions,
displaying greater variability in the region of binding.

  <details >
  <summary style="bold">
  <b><i>See animation of rigid-body minimization (it0):</i></b>
  </summary>
  <figure align="center">
    <img src="/images/haddock_mini.gif">
  </figure>
  </details>
  <br>


* **2. Semi-flexible simulated annealing in torsion angle space (it1)** <BR>
The second stage of the docking protocol introduces flexibility to the interacting partners through a three-step
molecular dynamics-based refinement in order to optimize the interface packing. It is worth noting that flexibility in
torsion angle space means that bond lengths and angles are still frozen. The interacting partners are first kept rigid
and only their orientations are optimized. Flexibility is then introduced in the interface, which is automatically
defined based on an analysis of intermolecular contacts within a 5Å cut-off. This allows different binding poses coming
from it0 to have different flexible regions defined. Residues belonging to this interface region are then allowed to
move their side-chains in a second refinement step. Finally, both backbone and side-chains of the flexible interface
are granted freedom.
The AIRs again play an important role at this stage since they might drive conformational changes.

  <details >
  <summary style="bold">
  <b><i>See animation of semi-flexible simulated annealing (it1):</i></b>
  </summary>
  <figure align="center">
    <img src="/images/haddock_sa.gif">
  </figure>
  </details>
  <br>


* **3. Refinement in Cartesian space with explicit solvent (water)** <BR>
The final stage of the docking protocol allows to immerse the complex in a solvent shell to improve the energetics of the
interaction. HADDOCK currently supports water (TIP3P model) and DMSO environments. The latter can be used as a membrane
mimic. In this short explicit solvent refinement the models are subjected to a short molecular dynamics simulation at
300K, with position restraints on the non-interface heavy atoms. These restraints are later relaxed to allow all side
chains to be optimized. In the 2.4 version of HADDOCK, the explicit solvent refinement is replaced by default by a simple 
energy minimisation as benchmarking has shown solvent refinement does not add much to the quality of the models. This allows to save time.

  <details >
  <summary style="bold">
  <b><i>See animation of refinement in explicit solvent (water):</i></b>
  </summary>
  <figure align="center">
    <img src="/images/haddock_water.gif">
  </figure>
  </details>
  <br>


The performance of this protocol depends on the number of models generated at each step. Few models are less
probable to capture the correct binding pose, while an exaggerated number will become computationally unreasonable. The
standard HADDOCK protocol generates 1000 models in the rigid body minimization stage, and then refines the best 200 
(ranked based on the HADDOCK score) in both it1 and water. Note, however, that while 1000 models are generated by default
in it0, they are the result of five minimization trials and for each of these the 180 degrees symmetrical solution is also
sampled. Thus, the 1000 models written to disk are effectively the sampling results of the 10.000 docking poses.

The final models are automatically clustered based on a specific similarity measure - either the *positional interface
ligand RMSD* (iL-RMSD) that captures conformational changes about the interface by fitting on the interface of the
receptor (the first molecule) and calculating the RMSDs on the interface of the smaller partner, or the *fraction of
common contacts* (current default) that measures the similarity of the intermolecular contacts. For RMSD clustering,
the interface used in the calculation is automatically defined based on an analysis of all contacts made in all models.

The new 2.4 version of HADDOCK also allows to coarse grain the system, which effectively reduces the number of 
particles and speeds up the computations. We are using for this the [MARTINI2.2 force field](https://doi.org/10.1021/ct300646g){:target="_blank"}, 
which is based on a four-to-one mapping of atoms on coarse-grained beads.

<hr><hr>
## The information at hand

Let us first inspect the available data, namely the various structures (or AlphaFold models) as well as
the information from MS we have at hand to guide the docking. After unpacking the archive provided for this tutorial (see [Setup](#setuprequirements) above),
you should see a directory called `RNA-Pol-III-2026` with the following subdirectories in it:

  * __cryo-EM__: This directory contains a 9Å cryo-EM map of the RNA Pol III (PolIII_9A.mrc).
  
  * __disvis__: This directory contains text files called `xlinks-*.txt` describing the cross-links between the domains named in the file name (e.g. `xlinks-core-C82.txt`).
These files are in the format required to run DISVIS. The directory also contains the results of the DISVIS analysis of the core and C82-C34wHTH3 in `results-core-C82-C34-wHTH3`

  * __docking__: This directory contains json files containing all the parameters and input data for HADDOCK. Those are reference files of the docking setup and allow to repeat the modelling using the `Submit File` option of the HADDOCK2.4 web server:
    * `RNA-PolIII-core-C82-C34-wHTHs-C31pept.json`: Docking as described in this tutorial
    
  * __input-pdbs__: This directory contains the HADDOCK-ready input PDB files for the various domains
    * `A_PolIII-5fja-core.pdb`: The core region of Pol III with non-overlapping residue numbering (chain A)
    * `B_C82-alphafold-trimmed.pdb`: The AlphaFold model of C82 excluding the disordered long loops (chain B)
    * `BC_C82-C34-alphafold-trimmed.pdb`: The AlphaFold-multimer model of C82 and C34 excluding the disordered long loops (chains B + C)
    * `BE_C82-C34-wHTH3-alphafold-trimmed.pdb`: The AlphaFold-multimer model of C82 and the third helix-turn-helix domain of C34 excluding the disordered long loops (chains B + E)
    * `C_C34_wHTH1-alphafold.pdb`: The AlphaFold model of the first helix-turn-helix domain of C34 (chain C)
    * `D_C34_wHTH2-alphafold.pdb`: The AlphaFold model of the second helix-turn-helix domain of C34 (chain D)
    * `F_C31_alphafold.pdb`: The AlphaFold model of C31 - an unreliable model (chain F)
    * `F_C31_alphafold-K91-peptide.pdb`: The peptide containing Lysine 91 from C31 AlphaFold model (chain F) 
    * `G_C31_alphafold-K111-peptide.pdb`: The peptide containing Lysine 111 from C31 AlphaFold model (chain G) 

  * __restraints__:
    * `xlinks-all-core-C82-C34-wHTH1-wHTH2-C31-K91-K111.tbl`: This file contains all cross-links between the core, C82, C34 domains 
                                                  and two peptides containing Lys 91 and Lys 111 from the C31 domain (chains F and G, respectively)
    * `C31-C34-connectivities.tbl`: Connectivity restraints between the C34 domains and between the C31 peptides
    * `restraints-combined.tbl`: The combination of those two files

* __AF-multimer__:
    * `C82-C34-wo-template`: AF-multimer run results for predicting C82-C34 binding.
    * `fasta-seqs`: Fasta sequences for the mobile monomers that can be used for further AF2 modeling.   

From MS, we have experimentally determined cross-links between the various domains. We have only kept  here  the inter-domain cross-links relevant for  this tutorial.
The cross-links are taken from ([Ferber et al. 2016](https://www.nature.com/articles/nmeth.3838){:target="_blank"}. These are the files present in the `disvis` directory. As an example here
are the cross-links identified between the core (chain A) and C82 (chain B):

<pre style="background-color:#DAE4E7">
A 5394 CB B 472 CB 0.0 30.0
A 5394 CB B 520 CB 0.0 30.0
</pre>

This is the format used by DisVis to represent the cross-links. Each cross-link definition consists of eight fields:

* chainID of the 1st molecule
* residue number
* atom name
* chainID of the 2nd molecule
* residue number
* atom name
* lower distance limit
* upper distance limit


<hr><hr>
## Inspecting the AlphaFold models


For C82, C34, and C31, we will make use of the AlphaFold models. Before downloading those models from the [AlphaFold Database](https://alphafold.ebi.ac.uk){:target="_blank"} and use them blindly for modelling, it is crucial to first carefully assess their quality. For docking purposes the disordered regions should be removed as those will only lead to problems during the modelling.


<a class="prompt prompt-question">
    How should we interpret AlphaFold's predictions? What are the predicted LDDT (pLDDT), PAE, iptm?
</a>

_Tip_: Try to find information about the prediction confidence at [https://alphafold.ebi.ac.uk/faq](https://alphafold.ebi.ac.uk/faq){:target="\_blank"}. A nice summary can also be found [here](https://www.rbvi.ucsf.edu/chimerax/data/pae-apr2022/pae.html){:target="\_blank"}.


Let's now take a look at the models for the three monomers that we want to dock (C82, C34, and C31).


### C82 AlphaFold model

The C82 AlphaFold model can be accessed [here](https://alphafold.ebi.ac.uk/entry/P32349){:target="\_blank"}.

<a class="prompt prompt-info">
Inspect the 3D model and in particular the color-coding which indicates the model confidence.
</a>

<a class="prompt prompt-info">
Also consider the Predicted aligned error displayed as a matrix.
</a>

<a class="prompt prompt-question">
   Can you identify the poorly predicted regions?
</a>

<details style="background-color:#DAE4E7">
  <summary style="font-weight: bold">
    <i>See the AlphaFold model and PAE plot</i>
  <br>
  </summary>
  <figure align="center">
   <img src="/education/HADDOCK24/RNA-Pol-III/C82-alphafold.png">
  </figure>
  <br>
</details>
<br>


A trimmed model of C82 has been provided with the data for this tutorial. Inspect it in VIAMD by dropping it on the viewport.

<a class="prompt prompt-viamd">
Drag-and-drop <b>input-pdbs/B_C82-alphafold-trimmed.pdb</b> onto the VIAMD viewport (it will be shown as a Cartoon coloured by chain ID).
</a>

_Note_: The per-residue pLDDT confidence colouring and the PAE matrix are read from the AlphaFold database page (or the provided PNG plots). VIAMD's Haddock tool colours structures **by chain**, which is what we use here for the structural comparison.

<a class="prompt prompt-question">
   What are the differences with the model from the AlphaFold database?
</a>

<br>
### C34 AlphaFold model

The C34 AlphaFold model can be accessed [here](https://alphafold.ebi.ac.uk/entry/P32910){:target="\_blank"}.

<a class="prompt prompt-info">
Inspect the 3D model and in particular the color-coding which indicates the model confidence.
</a>

<a class="prompt prompt-info">
Also consider the Predicted aligned error displayed as a matrix.
</a>

<a class="prompt prompt-question">
   Can you identify the poorly predicted regions?
</a>

<details style="background-color:#DAE4E7">
  <summary style="font-weight: bold">
    <i>See the AlphaFold model and PAE plot</i>
  <br>
  </summary>
  <figure align="center">
   <img src="/education/HADDOCK24/RNA-Pol-III/C34-alphafold.png">
  </figure>
  <br>
</details>
<br>


C34 consists of three [winged-helix-turn-helix](https://en.wikipedia.org/wiki/Helix-turn-helix#Winged_helix-turn-helix){:target="\_blank"} (wHTH) domains. 

<a class="prompt prompt-question">
   Can you identify them in the model? 
</a>

__Tip__: In the AlphaFold page you can select a block in the PAE matrix that will automatically be highlighted in the model. 

<a class="prompt prompt-question">
   How well defined are the three wHTH domains? 
</a>

<a class="prompt prompt-question">
   How well defined are their relative orientations? The position of which wHTH domain is less well defined with respect to the others?
</a>

__Tip__: To assess how well defined the relative positions of the domains are consider the off-diagonal blocks of the PAE matrix connecting them. 


Since we do have a number of cross-links between wHTH1 and wHTH2, let's check if the AlphaFold model satisfies those.
For this we will inspect in VIAMD the provided trimmed model of C34.

Load the trimmed C34 model (`C_C34-alphafold-trimmed.pdb`) into VIAMD:

<a class="prompt prompt-viamd"> Drag-and-drop <b>C_C34-alphafold-trimmed.pdb</b> onto the VIAMD viewport.</a>

Let's now check if this model actually fits the cross-links identified between the first two wHTH domains.
These cross-links are the following CB–CB pairs (within chain C of the trimmed model):

<pre style="background-color:#DAE4E7">
C:62 CB  —  C:82 CB
C:62 CB  —  C:83 CB
C:62 CB  —  C:123 CB
C:65 CB  —  C:82 CB
C:65 CB  —  C:123 CB
C:65 CB  —  C:126 CB
C:65 CB  —  C:135 CB
</pre>

To have VIAMD draw and measure these cross-links, load a restraint table containing them:

<a class="prompt prompt-viamd">
Analysis → Haddock → Setup, then under <b>Restraints</b> click <b>Browse restraints</b> and select a CNS/HADDOCK <code>.tbl</code> file containing the wHTH1–wHTH2 cross-links (the <code>restraints/xlinks-all-core-C82-C34-wHTH1-wHTH2-C31-K91-K111.tbl</code> file contains them).
</a>
<a class="prompt prompt-viamd">
Open Analysis → Haddock → Analysis and go to the <b>Restraints</b> tab.
</a>

The Restraints tab lists every restraint together with its current distance in the loaded model, and draws each one in the
viewport: **satisfied** restraints are drawn **green** and **violated** ones **red**. The reported distances are the
Euclidian CB–CB distances.

<a class="prompt prompt-info">
Now inspect the various cross-link distances in the Restraints tab (focus on the wHTH1–wHTH2 pairs listed above).
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which ones are not satisfied?
</a>

__Note__ that the reported distances are Euclidian distances. In reality, the cross-linker will have to follow the
surface of the molecule which might results in a longer effective distance. A proper comparison would require
calculating the surface distance instead. Such an analysis can be done with the [jwalk](https://github.com/Topf-Lab/Jwalk){:target="_blank"} 
or [nrgxl](https://nrgxl.pasteur.fr){:target="_blank"} software.




<br>
### C82-C34 AlphaFold-multimer model

We have generated this model using the [Colab version of Alphafold](https://github.com/sokrypton/ColabFold){:target="_blank"}. The results are provided in the data you downloaded in the `AF2-multimer/C82-C34-wo-template` directory. You can inspect the pdb models together with the png files, which contain the plDDT and PAE analysis calculated per model.

<a class="prompt prompt-viamd">
Drag-and-drop <b>C82C34_873a4_unrelaxed_rank_1_model_1.pdb</b> onto the VIAMD viewport to inspect the fold (shown as Cartoon coloured by chain).
</a>

_Note_: VIAMD colours the multimer by chain, which lets you tell the two subunits apart. The per-residue **pLDDT** confidence
colouring is read from the provided PNG plots (or the ColabFold output); the **PAE** matrix is likewise read from the
provided PNG files below.

<a class="prompt prompt-info">
Consider the Predicted aligned error displayed as a matrix.
</a>

<a class="prompt prompt-question">
   Can you identify the poorly predicted regions? Focus here on the different domains.
</a>

<details style="background-color:#DAE4E7">
  <summary style="font-weight: bold">
    <i>See the AlphaFold-multimer PAE plot</i>
  <br>
  </summary>
  <figure align="center">
   <img src="/education/HADDOCK24/RNA-Pol-III/C82-C34_PAE-alphafold.png">
  </figure>
</details>
<br>

<a class="prompt prompt-question">
   Which one of the three C34 wHTH domain orientation is best defined with respect to C82? 
</a>

<details style="background-color:#DAE4E7">
  <summary style="font-weight: bold">
    <i>See answer</i>
  </summary>
  <br>
  <p>From an analysis of the diagonal blocks we can identify the three wHTH domains, whose structure is well predicted. When considering the off-diagonal blocks, the last domain of C34, wHTH3, seems to be the best defined with respect to C82. We will make use of this in our modelling in this tutorial. Since the orientation of the other domains are not well defined with respect to C82, we will treat them as separate entities during our modelling.</p>
<br>
</details>
<br>

In the following, for the DisVis and PowerFit analyses, we will therefore use a model containing C82 and only the wHTH3 domain of C34.
This model is provided as `BE_C82-C34-wHTH3-alphafold-trimmed.pdb` in the `input-pdbs` directory (C82 as chain B and C34 wHTH3 as chain E).


<br>
### C31 AlphaFold model

The C31 AlphaFold model can be accessed [here](https://alphafold.ebi.ac.uk/entry/C7GXV1){:target="\_blank"}.

<a class="prompt prompt-info">
Inspect the 3D model and in particular the color-coding which indicates the model confidence.
</a>

<a class="prompt prompt-info">
Also consider the Predicted aligned error displayed as a matrix.
</a>

<a class="prompt prompt-question">
   How much trust do you have in this model?
</a>

<details style="background-color:#DAE4E7">
  <summary style="font-weight: bold">
    <i>See the AlphaFold model and PAE plot</i>
  <br>
  </summary>
  <figure align="center">
   <img src="/education/HADDOCK24/RNA-Pol-III/C31-alphafold.png">
  </figure>
  <br>
</details>
<br>


It should be rather evident that the prediction confidence for C31 is low. As such it does not make sense to use it as is during the modelling.
But since there are a number of detected cross-links for this domain, in particular with the core and the C82 domains, we could consider including peptide fragments around the cross-linked lysines in the modelling. Two peptide fragments containing respectively K19 and K111 for which cross-links were detected can be found in the `input-pdbs` directory.


<hr><hr>
## Using DISVIS to visualize the interaction space and filter false positive restraints


### Introduction to DISVIS

DisVis is a software developed in our lab to visualise and quantify the information content of distance restraints
between macromolecular complexes. It is open-source and available for download from our [Github repository][link-disvis]{:target="_blank"}.
To facilitate its use, we have developed a [web portal][link-disvis-web]{:target="_blank"} for it.

DisVis performs a full and systematic 6 dimensional search of the three translational and rotational degrees of freedom to
determine the number of complexes consistent with the restraints. It outputs information about the inconsistent/violated
restraints and a density map that represents the center-of-mass position of the scanned chain consistent with a given
number of restraints at every position in space.

DisVis requires three input files: atomistic structures of the biomolecules to be analysed and a text file containing the list of distance restraints between the two molecules .
This is also the minimal required input for the web server to setup a run.  

DisVis and  its webserver are described in:

* G.C.P. van Zundert, M. Trellet, J. Schaarschmidt, Z. Kurkcuoglu, M. David, M. Verlato, A. Rosato and A.M.J.J. Bonvin.
[The DisVis and PowerFit web servers: Explorative and Integrative Modeling of Biomolecular Complexes.](https://doi.org/10.1016/j.jmb.2016.11.032){:target="_blank"}.
_J. Mol. Biol._. *429(3)*, 399-407 (2016).

* G.C.P van Zundert and A.M.J.J. Bonvin.
[DisVis: Quantifying and visualizing accessible interaction space of distance-restrained biomolecular complexes](https://doi.org/doi:10.1093/bioinformatics/btv333){:target="_blank"}.
  _Bioinformatics_ *31*, 3222-3224 (2015).

<hr>
### Analysing the Pol III domain-domain interactions with DISVIS

Before modelling Pol III, we will first run DisVis using the cross-links for the various pairs of domains to both 
assess the information content of the cross-links and detect possible false positives. For the latter, please note that DisVis does not account for
conformational changes. As such, a cross-link flagged as possible false positive might also simply reflect a conformational change occuring upon binding.

We have cross-links available for 9 pairs of domains (see the `disvis` directory from the downloaded data). As an illustration of running DisVis, we will here
setup the analysis for the Pol III core (chain A) and the C82-C34wHTH3 model (chains B and E).

DisVis itself runs on the **web server** (this part is unchanged). To run it, go to

<a class="prompt prompt-info" href="https://wenmr.science.uu.nl/disvis" target="_blank">https://wenmr.science.uu.nl/disvis</a>

This page holds a short description of the server, how to cite it, and the submission form. You need to be logged in to see it.

#### Step1: Register to the server (if needed) or login

[Register][link-disvis-register]{:target="_blank"} for getting access to the web server (or use the credentials provided in case of a workshop).

If you are not logged in, the DisVis page shows the login form: click on its "**Register**" button and fill the required information.
After registering, you will receive an email with a link to confirm your email address and activate your account.

If you already have credentials, simply log in on the [DisVis page][link-disvis-submit]{:target="_blank"}.


#### Step2: Define the input files and parameters and submit

Once logged in, the [input form][link-disvis-submit]{:target="_blank"} is shown on the DisVis page.

From the `input-pdbs` directory select:

<a class="prompt prompt-info">Fixed chain → A_PolIII-5fja-core.pdb</a>
<a class="prompt prompt-info">Scanning chain → BE_C82-C34-wHTH3-alphafold-trimmed.pdb</a>

From the `disvis` directory select:

<a class="prompt prompt-info">Restraints → xlinks-core-C82.txt</a>

_Note_: There are no cross-links between the core and the wHTH3 domain of C34. The restraints file therefore only contains the cross-links between the core and C82.

Once the fields have been filled in, you can submit your job to our server
by clicking on "**Submit**" at the bottom of the page.

If the input fields have been correctly filled you should get a message
indicating that your run has been successfully submitted, and be redirected to a status page.
The status page checks the progress of the job every few seconds, and takes you to the results page once the job is done.
You can also find your job later in your [Workspace](https://wenmr.science.uu.nl/workspace){:target="_blank"}.
The runtime of this example case is about 1 minute on our server using CPUs. 
However the load of the server as well as pre- and post-processing steps might substantially increase the waiting time.

If you want to learn more about the meaning of the various parameters, you can go to:

<a class="prompt prompt-info" href="https://wenmr.science.uu.nl/disvis/" target="_blank">https://wenmr.science.uu.nl/disvis</a>

Then click on the "**Manual**" menu.

The rotational sampling interval option is in
degrees and defines how tightly the three rotational degrees of freedom will be
sampled. Voxel spacing is the size of the grid's voxels that will be cross-correlated during the 3D translational search.
Lower values of both parameters will cause DisVis to perform a finer search, at the
expense of increased computational time. The default values are `15°` and `2.0Å` for a quick scanning and `9.72°` and `1.0Å`
for a more thorough scanning ("**Quick scanning**" and "**Complete scanning**" in the "**Scanning**" section of the form;
the parameters can only be changed after selecting "**Custom scanning**").
For the sake of time, in this tutorial we will keep the default quick scanning settings (`15.00°` and `2.0Å`).
The number of processors used for the calculation is fixed to 4 processors on the web server side.
This number can of course be changed when using the local version of DisVis.

<hr>
#### Analysing the results in VIAMD

Once your job has completed, download the results archive (the "**Download**" button on the results page gives you a folder
containing `accessible_complexes.out`, `violations.out`, `z-score.out` and `accessible_interaction_space.mrc`). Pre-calculated
results are already provided in the data folder you downloaded for this tutorial, in the
`disvis/results-core-C82-C34-wHTH3` directory.

Instead of opening the web `report.html`, we will inspect these results directly in **VIAMD's Haddock tool**.

First load the fixed chain so we can see the accessible interaction space around it:

<a class="prompt prompt-viamd">
Drag-and-drop <b>disvis/results-core-C82-C34-wHTH3/fixed_chain.pdb</b> onto the viewport (this is the Pol III core, matching <code>input-pdbs/A_PolIII-5fja-core.pdb</code>).
</a>

Then load the DisVis results folder:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b>, under <b>DisVis</b>, click the <b>Browse</b> button and select the results folder
<b>disvis/results-core-C82-C34-wHTH3</b> (it must contain <code>accessible_complexes.out</code>, <code>violations.out</code>
and <code>z-score.out</code>), then click <b>Load</b>.
</a>
<a class="prompt prompt-viamd">
Click <b>Show DisVis map</b> to display the accessible interaction space (<code>accessible_interaction_space.mrc</code>) as a density around the core.
</a>

The accessible interaction space is a density map whose voxels hold the number of restraints satisfied at that
center-of-mass position. You can switch between the views for the different N (at least N restraints satisfied) by
**adjusting the density isosurface level** in VIAMD's density/volume controls: raising the isosurface level shrinks the
space to the region satisfying **more** restraints (here N = 2), while a lower level shows the broader region satisfying
**at least one** restraint (N ≥ 1).

Now open the DisVis detail tables:

<a class="prompt prompt-viamd">
Open <b>Haddock Analysis</b> and go to the <b>DisVis</b> tab. It shows three tables read from the loaded results:
<b>Accessible complexes</b> (number of complexes consistent with at least N restraints, sortable), <b>Violations</b> (the
fraction-of-complexes-violating-each-restraint matrix) and <b>z-scores</b> (sortable; a z-score above 1 is shown in
<b>red</b> as a likely false positive).
</a>

The meaning of each table is as follows:

* `Accessible complexes`: Summary of the statistics for number of complexes consistent with at least N number of restraints.
 The statistics are displayed for all N levels, from the total number of restraints provided in the restraints file (here `xlinks-core-C82.txt`) down to 0.
* `Violations` (fraction of complexes violating each restraint): shows how often a specific restraint is violated for all models consistent with
a given number of restraints. The higher the violation fraction of a specific restraint, the more likely it is to be a false positive.
If solutions have been found that are consistent with all restraints provided, this table should be ignored.
* `Z-scores`: For each restraint provided as input, a z-Score is provided, giving an indication of how likely it is that the restraint is a false positive.
The higher the score, the more likely it is that a restraint might be a false positive. Restraints with a z-Score above 1 are highlighted in red.
If DisVis finds complexes consistent with all restraints, the z-Scores are still displayed, but should be ignored.

The tables can be sorted by clicking on a column header.

_Note_: The interactive web `report.html` is still available (open it through a local web server from the results
directory, e.g. `cd disvis/results-core-C82-C34-wHTH3 && python3 -m http.server`, then open
[http://localhost:8000/report.html](http://localhost:8000/report.html){:target="_blank"}). It shows the same numbers; here we
read them in VIAMD so that all local analysis happens in one tool.

<a class="prompt prompt-question"> Using the different descriptions of the sections we provided above together with the information
in the DisVis tables, are there any likely false positive restraints according to DisVis?</a>

In our case, you should observe that DisVis found solutions consistent with both restraints submitted for the core-C82 interaction.

When DisVis fails to identify complexes consistent with all provided restraints during quick scanning, it is advisable to rerun with the complete scanning parameters before removing all putative false positive restraints (or remove only the most violated ones and rerun with complete scanning). It is possible that a more thorough sampling of the interaction space will yield complexes consistent with all restraints or at least reduce the list of putative false positive restraints.

Now look again at the accessible interaction space in the viewport, and change the isosurface level to see how requiring more
restraints to be satisfied reduces it.

<a class="prompt prompt-question">
   How restrictive are the cross-links in defining the position of C82-C34wHTH3 around the core? Or put differently: How well-defined is the interaction space around the core?
</a>

_Remember_ that the displayed interaction space is the region where the center of mass of the second molecule can be put while satisfying the distance restraints, contacting and not clashing with the first molecule.

All input and output files, including the accessible interaction space as a density map (`accessible_interaction_space.mrc`), can be downloaded
with the "**Download**" button at the bottom of the results page, for example to analyse them further together with other structures (as we just did in VIAMD).

<hr>
#### Checkpoint: the DisVis analysis as a VIAMD workspace

A ready-made VIAMD workspace reproduces the state you should have at this point. After doing the steps above (or if you want
to skip them), drop it in to compare:

<a class="prompt prompt-viamd">
Drag-and-drop <b>viamd/disvis-checkpoint.via</b> onto VIAMD. It loads the Pol III core (<code>fixed_chain.pdb</code>) with the
DisVis accessible interaction space (<code>accessible_interaction_space.mrc</code>) shown as a density, and the DisVis results
folder loaded so the three tables are filled in <b>Haddock Analysis → DisVis</b>. Adjust the density isosurface level to
explore the N ≥ 1 and N = 2 regions.
</a>


<hr>
### Converting DISVIS restraints into HADDOCK restraints

In principle you should repeat the DisVis analysis for all pairs to detect possible false positives. 
For the provided data, however, all cross-links can be satisfied simultaneously, i.e. DISVIS does not identify false positives.
Before setting up the docking, we need to generate the distance restraint file for the cross-links in a format suitable for HADDOCK.
HADDOCK uses [CNS][link-cns]{:target="_blank"} as its computational engine. A description of the format for the various restraint types supported by HADDOCK can
be found in our [Nature Protocols](https://www.nature.com/nprot/journal/v5/n5/abs/nprot.2010.32.html){:target="_blank"} paper, Box 4.

Distance restraints are defined as:

<pre>
assi (selection1) (selection2) distance, lower-bound correction, upper-bound correction
</pre>

The lower limit for the distance is calculated as: distance minus lower-bound correction
and the upper limit as: distance plus upper-bound correction

The syntax for the selections can combine information about chainID - `segid` keyword -, residue number - `resid`
keyword -, atom name - `name` keyword.
Other keywords can be used in various combinations of OR and AND statements. Please refer for that to the [online CNS manual][link-cns]{:target="_blank"}.

As an example, a distance restraint between the CB carbons of residues 10 and 200 in chains A and B with an
allowed distance range between 10 and 20Å can be defined as:

<pre>
assi (segid A and resid 10 and name CB) (segid B and resid 200 and name CB) 20.0 10.0 0.0
</pre>

<a class="prompt prompt-question">
Can you think of a different way of defining the target distance and its lower and upper corrections while maintaining the same
allowed range?
</a>


In VIAMD you can generate this CNS/HADDOCK `.tbl` file directly from a DisVis cross-link file with the Haddock tool, without
leaving the program:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b>, under <b>Restraints</b>, click <b>Convert DisVis .txt to .tbl</b> and select a DisVis cross-link
file (e.g. <b>disvis/xlinks-core-C82.txt</b>, whose columns are <code>segid resid name  segid resid name  min max</code>).
VIAMD writes the corresponding HADDOCK <code>.tbl</code> restraint table.
</a>

The same conversion can also be done on the command line under Linux (or OSX), from a DisVis restraint input file, e.g.
`xlinks-core-C82.txt`, with the following command (one line) in a terminal window:

<a class="prompt prompt-linux">
cat xlinks\-core\-C82.txt| awk \'{if (NF == 8) {print \"assi (segid \",$1,\" and resid \",$2,\" and name \",$3,\") (segid \",$4,\" and resid \",$5,\" and name \",$6,\") \",$8,$8,$7}}\' > xlinks\-core\-C82.tbl
</a>

A pre-generated CNS/HADDOCK formatted restraints file containing all cross-links is available in the `restraints` directory as:

  * `xlinks-all-core-C82-C34-wHTH1-wHTH2-C31-K91-K111.tbl`
  
Inspect it (open it as a text file)

<a class="prompt prompt-question">
We used CB atoms to define the restraints in the disvis restraint file. Can you find those is this file?
Are there other atoms defined? What could those be? (Hint... MARTINI)
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<br>
<p>Additional atoms are included in the distance restraints definitions: <i>BB</i>. These correspond to the backbone beads in the MARTINI representation.</p>
</details>
<br>

In the restraints directory provided, there is an additional restraint file: `C31-C34-connectivities.tbl`.
Inspect its content.

<a class="prompt prompt-question">
What are those restraints for?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<br>
<p>C34 consists of three winged-helix-turn-helix domains which could be docked separately in principle. These are connected by flexible linkers.
The defined restraints impose upper limits to the distance between the C- and N-terminal domains of the the domains. The upper limit was estimated as the number of missing segments/residues * 4.5Å (a typical distance observed in diffraction data for amyloid fibrils, representing a CA-CA distance in an extended conformation).
The same applies to C31 for which only two peptide fragments will be used to be able to make use of the cross-link restraints.</p>
</details>
<br>

_Note_: You should notice that the restraints are duplicated (actually 4 times). This is a way to tell HADDOCK to give more weight to those restraints.


<hr><hr>
## Modelling the complex by docking with cross-links only, using as starting conformations the models fitted into the cryo-EM map

We will start by fitting the largest components (core and C82) into the 9Å cryo-EM map using our PowerFit web server.
These fitted models will then be used as input for the docking with cross-links, keeping those fixed at their original position.


<hr>
### Introduction to PowerFit

PowerFit is a software developed in our lab to fit atomic resolution
structures of biomolecules into cryo-electron microscopy (cryo-EM) density maps.
PowerFit performs a rigid body fitting, calculating the
cross-correlation, a common measure of the goodness-of-fit, between the atomic
structure and the density map. It performs a systematic 6-dimensional scan of
the three translational and three rotational degrees of freedom. In short,
PowerFit will try to systematically fit the structure in different orientations at every position
in the map and calculate a cross-correlation score for each of them.

PowerFit is open-source and available for download from our [Github repository][link-powerfit]{:target="_blank"}.
To facilitate its use, we have developed a [web portal][link-powerfit-web]{:target="_blank"} for it.

The server runs the multi-core version of the software on our local resources.
It only requires a web browser to work and benefits from the latest
developments in the software, based on a stable and tested workflow. Next to providing an automated workflow around
PowerFit, the web server also summarizes and highlights the results in a single page including some visualization of the
PowerFit output using [MolViewSpec](https://molstar.org/mol-view-spec/){:target="_blank"}.

For more details about PowerFit and its usage we refer to a related [online tutorial](/education/Others/powerfit-webserver){:target="_blank"}.

<hr>
### Fitting PolIII-core and C82+C34wHTH3 into the 9Å cryo-EM map

PowerFit runs on the **web server** (this part is unchanged). To run PowerFit, go to

<a class="prompt prompt-info" href="https://wenmr.science.uu.nl/powerfit" target="_blank">https://wenmr.science.uu.nl/powerfit</a>

On this page, you will find the most relevant information about the server as well as the submission form.

Once logged in, the [input form][link-powerfit-submit]{:target="_blank"} is shown on the PowerFit page.

Complete the form by filling the required fields and selecting the respective files
(most browsers should also support dragging the files onto the selection button):

<a class="prompt prompt-info">Input structure → A_PolIII-5fja-core.pdb</a>
<a class="prompt prompt-info">Cryo-EM map → PolIII_9A.mrc</a>
<a class="prompt prompt-info">Resolution (Å) → 9.0</a>

The other parameters are found under "**Optional Parameters**" (click "**Show**" to display them).
For this tutorial we keep their default values, including a rotational sampling of 10 degrees.

Once the fields have been filled in you can submit your job to our server
by clicking on "**Submit**" at the bottom of the page.

If the input fields have been correctly filled you should get a message
indicating that your run has been successfully submitted, and be redirected to a status page.
While performing the search, the PowerFit web server will update you on the progress of the
job by refreshing the status every few seconds. You can also close the page and find your job back later in your
[Workspace](https://wenmr.science.uu.nl/workspace){:target="_blank"}.
The runtime of this example case is below 2 minutes on our server. However the load of the server as well as
pre- and post-processing steps might substantially increase the time until the results are available.

While the calculations are running, you can have a look at the [PowerFit manual][link-powerfit-help]{:target="_blank"}
for the meaning of the various input parameters (including the ones under "**Optional Parameters**").
The rotational sampling interval is given in degrees and defines how tightly the three rotational degrees of freedom will be
sampled. Lower values will cause PowerFit to perform a finer search, at the expense of increased computational time.

#### Analysing the results

Once your job has completed, and provided you did not close the status page, you will be automatically redirected to the results
page (otherwise, open it from your [Workspace](https://wenmr.science.uu.nl/workspace){:target="_blank"}).
If you don't want to wait for your run to complete, you can access the results of a run with the same input
[**here**](https://wenmr.science.uu.nl/powerfit/result/1857601){:target="_blank"}.

The interactive results page shows the fitted solutions in the density map and a table with their scores.
The higher the cross-correlation score the better the fit. But also important is the Fisher z-score (the higher the better),
which, together with its associated number of standard deviations (σ difference), is an excellent indicator of the accuracy of a fit
(see for details [van Zundert and Bonvin, J. Struct. Biol. (2016)](https://doi.org/10.1016/j.jsb.2016.06.011){:target="_blank"}
and the [PowerFit manual][link-powerfit-help]{:target="_blank"}).
To enhance the interpretation of the results in the `Solutions` table, the entries are colored in a green gradient up to
a sigma difference of 3.

_Note_: The **Fisher z-score** and the **σ difference** are PowerFit-specific quantities. They are shown on the PowerFit
results page and can also be read later in **VIAMD's PowerFit tab** (which reads them from `solutions.out`); they are
**not** computed by VIAMD.

<a class="prompt prompt-question">
How well defined is the top solution for the core, judging from its σ difference with the next solutions?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>The top solution for the core clearly stands out from the next ones: it has the largest Fisher z-score / σ difference and
is highlighted in dark green in the <i>Solutions</i> table. The fit of the core is thus well defined.</p>
</details>
<br>

To inspect the solutions further, download the results archive to your computer using the "**Download**" button at the bottom of your results page.
You will find in it the following files:

* `fit_N.pdb`: the best *N* fits, judged by the cross-correlation score.
* `solutions.out`: all the non-redundant solutions found, ordered by their cross-correlation score, as comma-separated values.
* `lcc.mrc`: a cross-correlation map showing, at each grid position, the highest cross-correlation score found during the search,
thus showing the most likely location of the center of mass of the structure.
* `powerfit.log`: a log file of the calculation, including the input parameters with date and timing information.
* `report.html` and `state.mvsj`: the report shown on the results page, with its 3D view.

For convenience, we have already provided pre-calculated results in the `cryo-EM/powerfit-PolIII-core` directory in the data downloaded for this tutorial.
The `fit_1.pdb` file corresponds to the top solution predicted by PowerFit. You can inspect it and see how well it fits into the cryo-EM map
directly in **VIAMD** (see instructions below).

<a class="prompt prompt-info">
Repeat the above procedure, but this time for the C82+C34wHTH3 AlphaFold model (BE_C82-C34-wHTH3-alphafold-trimmed.pdb).
</a>

The results of a run with this input are available [**here**](https://wenmr.science.uu.nl/powerfit/result/1857662){:target="_blank"},
and pre-calculated results in the `cryo-EM/powerfit-PolIII-C82-C34-wHTH3` directory.
For this model PowerFit finds only one solution.

<hr>
#### Checkpoint: the PowerFit fits as a VIAMD workspace

<a class="prompt prompt-viamd">
Drag-and-drop <b>viamd/powerfit-checkpoint.via</b> onto VIAMD. It loads the top core fit
(<code>powerfit-PolIII-core/fit_1.pdb</code>) inside the 9Å cryo-EM map (<code>PolIII_9A.mrc</code>) and the PowerFit results
folder, so the solutions and their scores are listed in <b>Haddock Analysis → PowerFit</b>. Adjust the density isosurface
level to see the structure inside the map.
</a>


<hr>
### Refining the fit in VIAMD

Let's see how well PowerFit performed in fitting and try to further optimize the fit using **VIAMD's Haddock tool**.

First inspect each PowerFit solution in the map. Load the cryo-EM map and the fitted model, then set the resolution to 9 Å:

<a class="prompt prompt-viamd">
Drag-and-drop <b>cryo-EM/PolIII_9A.mrc</b> onto the viewport (it is adopted as the Cryo-EM map). In <b>Haddock Setup</b>,
set <b>Resolution (A)</b> to <b>9.0</b>.
</a>
<a class="prompt prompt-viamd">
Drag-and-drop <b>cryo-EM/powerfit-PolIII-core/fit_1.pdb</b> onto the viewport.
</a>

VIAMD shows the structure as a Cartoon coloured by chain inside the map density. To see the structure inside the density,
**adjust the density isosurface level** in the volume controls (a higher level shrinks the envelope; too low a level shows
the map noise) — this replaces making the density transparent.

You can also inspect the PowerFit solutions directly in VIAMD's **PowerFit tab**, which reads PowerFit's own scores:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b>, under <b>PowerFit</b>, click <b>Browse</b> and select the PowerFit results folder
<b>cryo-EM/powerfit-PolIII-core</b> (it contains <code>solutions.out</code> and the <code>fit_*.pdb</code> files), then
click <b>Load</b>.
</a>
<a class="prompt prompt-viamd">
Open <b>Haddock Analysis</b> and go to the <b>PowerFit</b> tab. It lists each solution with PowerFit's own
<b>cross-correlation</b>, <b>Fisher z-score</b> and <b>relative z-score</b> (read from <code>solutions.out</code>, <b>not</b>
computed by VIAMD; the columns are sortable). Tick <b>Overlay solution centres of mass on the map</b> to draw every
solution's centre of mass coloured blue(low)→green(high) by cross-correlation; hovering a row marks its centre of mass and
clicking a row pins it and centres the camera on it while keeping the current scene (it does not switch to the lone fitted
molecule).
</a>

To read the quality of the fit:

<a class="prompt prompt-viamd">
Open <b>Haddock Analysis</b> and click <b>Analyze all models</b>. Read the <b>Map correlation</b> column for the model
(VIAMD's own simulated-map cross-correlation against a map simulated from the atoms at 9 Å).
</a>
<a class="prompt prompt-viamd">
Click <b>Apply best fit</b> to locally optimise the fit of the model into the cryo-EM map, then read the Map correlation
again. The result panel reports the mean map value, the centroid shift (Å), the 3×4 matrix, the rotation axis, the rotation
angle (degrees) and the translation. Use <b>Reset</b> to undo the fit.
</a>

<a class="prompt prompt-question">
Has the quality of the fit measured by correlation coefficient improved?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>After <b>Apply best fit</b> the Map correlation improves for both molecules, confirming that the local optimisation
moves each solution onto the density. The result panel reports the centroid shift and the small rotation that were applied,
which are modest — the PowerFit solutions were already close to the density and the local fit only nudges them into place.</p>
</details>
<br>

Now let's look at the clashes between the two separately-fitted molecules. The core and C82+C34wHTH3 were fitted into the
map **independently**, so where they meet they can overlap heavily. In VIAMD, clashes are counted between the **fixed chains**
and the **moving chains** of a single system, so we first **combine the two raw PowerFit fits into one complex**:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b>, under <b>Prepare HADDOCK input</b>, click <b>Add PDB(s) to complex</b> and select
<code>cryo-EM/powerfit-PolIII-core/fit_1.pdb</code> (the core, chain A). <b>Add PDB(s) to complex</b> stages files one folder
at a time and shows a count and the staged filenames, so click it again and select
<code>cryo-EM/powerfit-PolIII-C82-C34-wHTH3/fit_1.pdb</code> (C82+C34wHTH3, chains B, E) from its folder (<b>Clear</b> empties
the staged list). Then click <b>Combine into complex</b>: colliding chain IDs are remapped and the merged complex is shown in
the viewport.
</a>

_Note_: The merged complex becomes the shown system and appears in the Models table as a single <b>Frame 1</b> row (not as a
named Browse model) — this is expected. A pre-combined file is also provided if you prefer to skip the merge:
`cryo-EM/PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb`.

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b> set <b>Fixed chains</b> to <code>A</code> and <b>Moving chains</b> to <code>B E</code>.
</a>
<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> open the <b>Clashes</b> tab. Clashes are computed <b>automatically</b> for the shown model (there
is no button to press); the number of clashes is the number of rows in the table. Tick <b>Show clashes</b> to draw them in
the viewport (amber for mild, deep-orange for severe overlaps).
</a>

VIAMD counts clashes automatically using its default van der Waals overlap (0.6 Å) and hydrogen-bond allowance (0.4 Å)
criterion.

<a class="prompt prompt-question">
How many clashes are there between the core and C82+C34wHTH3?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>There are a great many clashes between the two independently-fitted molecules — on the order of <b>~1360</b> (comparable to
the <b>1370</b> reported by ChimeraX in the original tutorial). The Clashes tab fills with a long list of rows and, with
<b>Show clashes</b> ticked, you can see large regions where the two molecules clearly overlap. This is expected, since the
core and C82+C34wHTH3 were fitted into the map separately, with no knowledge of each other.</p>
</details>
<br>

<a class="prompt prompt-viamd">
Now optimise <b>each</b> molecule into the density, one after the other. The fits accumulate, so both are kept.
</a>
<a class="prompt prompt-viamd">
Set <b>Moving chains</b> to <code>A</code> and click <b>Apply best fit</b>: the core is locally fitted into the map.
</a>

<a class="prompt prompt-question">
How many clashes are there now between the core and C82+C34wHTH3?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>After optimising the core, the clash count drops noticeably: the Clashes tab (set <b>Fixed chains</b> = A,
<b>Moving chains</b> = B E to read it) is clearly shorter than before, though many interface clashes still remain.</p>
</details>
<br>

<a class="prompt prompt-viamd">
Now set <b>Moving chains</b> to <code>B E</code> and click <b>Apply best fit</b> again: C82+C34wHTH3 is fitted into the map
while the core keeps its just-optimised position (the fits stack; <b>Reset</b> restores both).
</a>
<a class="prompt prompt-viamd">
Set <b>Fixed chains</b> = A and <b>Moving chains</b> = B E to read the clashes between the two optimised molecules in the
<b>Clashes</b> tab.
</a>

<a class="prompt prompt-question">
How many clashes are left after optimizing the fit of both molecules?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>The count is lower still — down to roughly <b>~440</b> (the original reports 438 after optimizing both bodies in ChimeraX) —
but it does not reach zero: once both molecules are optimally placed in the density, a residual set of interface clashes
remains. These cannot be removed by rigid fitting alone — the interface needs to be refined with HADDOCK.</p>
</details>
<br>

<a class="prompt prompt-question">
What about the clashes? Is the fit between core and C82 better in terms of clashes?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>Yes — <b>Apply best fit</b> clearly removes many of the clashes: the number of rows in the Clashes tab drops markedly from
its initial value. But there are still regions where the two molecules clash, which we will resolve by refining the interface
with HADDOCK.</p>
</details>
<br>

Now save the fitted complex for refinement with HADDOCK. Both molecules must be saved as **one model** (with TER statements
between the chains), in the orientation of the density map. In VIAMD this is a single click:

<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> click <b>Save fitted PDB</b>. This writes the shown system, with the fitted chains in the map
frame, as a single model with TER between chains — exactly what HADDOCK needs.
</a>

A pre-processed PDB file is already available on disk in the `cryo-EM` directory: `PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb`.

<hr>
#### Checkpoint: the refined fit as a VIAMD workspace

<a class="prompt prompt-viamd">
Drag-and-drop <b>viamd/fit-clash-checkpoint.via</b> onto VIAMD. It loads the combined core+C82+C34wHTH3 complex
(<code>PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb</code>) inside the 9Å cryo-EM map, with <b>Fixed chains</b> = A and
<b>Moving chains</b> = B E set, so the <b>Clashes</b> tab reports the core–C82+C34wHTH3 clashes of the fitted complex.
</a>


<hr>
### Rescoring the fitted models with powerfit-score

The cross-correlation reported by PowerFit is calculated after applying a Laplace pre-filter to the density and
uses a core-weighted local cross-correlation score. These improve the detection of the correct fit, but give values
that cannot be directly compared with the correlation reported by VIAMD.
Models can be scored again, at their current position and without any rotation or translation, with the `powerfit-score` command
of the PowerFit software. Turning off the Laplace pre-filter gives cross-correlation values more comparable with those of VIAMD.

_Note_: `powerfit-score` is a **PowerFit command-line tool**. VIAMD does **not** reproduce the Laplace-filtered PowerFit
score; the values below are read from `powerfit-score` output, not from VIAMD.

`powerfit-score` is installed together with PowerFit (requires Python 3.11 or later), for example in a virtual environment:

<a class="prompt prompt-linux">
python3 \-m venv powerfit\-env<br>
source powerfit\-env/bin/activate<br>
pip install powerfit\-em<br>
</a>

See the [PowerFit installation instructions](https://www.bonvinlab.org/powerfit/installation.html){:target="_blank"} for more details.

From the `cryo-EM` directory, score the top PowerFit solution for the core, first with the default settings of PowerFit
and then without the Laplace pre-filter:

<a class="prompt prompt-linux">
powerfit\-score PolIII_9A.mrc 9 powerfit\-PolIII\-core/fit_1.pdb<br>
powerfit\-score PolIII_9A.mrc 9 powerfit\-PolIII\-core/fit_1.pdb \-\-no\-laplace<br>
</a>

The scores are written as comma-separated values, with the same columns as the `solutions.out` file of PowerFit
(`cc` is the cross-correlation, followed by the Fisher z-score and the relative z-score). Use `--out scores.csv`
to write them to a file instead of the screen.

Repeat this for the top solution for C82+C34wHTH3 and for the combined model you fitted in VIAMD:

<a class="prompt prompt-linux">
powerfit\-score PolIII_9A.mrc 9 powerfit\-PolIII\-C82\-C34\-wHTH3/fit_1.pdb \-\-no\-laplace<br>
powerfit\-score PolIII_9A.mrc 9 PolIII\-core\-C82\-C34\-wHTH3\-chimera\-fitted.pdb \-\-no\-laplace<br>
</a>

<a class="prompt prompt-question">
How do the cross-correlation values with and without the Laplace pre-filter compare? And how do those without it compare with the correlation reported by VIAMD?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>Without the Laplace pre-filter, the cross-correlation reported by <i>powerfit-score</i> is much higher than the
Laplace-filtered value: the pre-filter strongly suppresses the raw correlation. The non-Laplace values are much closer to a
plain cross-correlation and are therefore of the same kind as VIAMD's own <b>Map correlation</b> (which likewise reports a
high value for these well-fitted models). Note too that even with the default settings the <i>powerfit-score</i> value for a
solution differs slightly from the one reported by the PowerFit search in <i>solutions.out</i>, because <i>powerfit-score</i>
rebuilds the density and mask grids from the atomic coordinates instead of rotating precomputed ones. These Laplace/non-Laplace
comparisons remain PowerFit-specific and are not computed by VIAMD; VIAMD's Map correlation column uses its own simulated-map
cross-correlation.</p>
</details>
<br>


<hr>
### Refining the interface of the cryo-EM fitted models with HADDOCK

To refine the fitted models, we can use the [HADDOCK2.4 refinement interface](https://wenmr.science.uu.nl/haddock2.4/refinement/1){:target="_blank"} which offers different options to refine a complex.
Their performance to refine complexes obtained by individually fitting molecules into low to medium resolution EM maps is described in:

* T Neijenhuis, S.C. van Keulen and **A.M.J.J. Bonvin**. [Interface Refinement of Low-to-Medium Resolution Cryo-EM Complexes using HADDOCK2.4](https://doi.org/10.1016/j.str.2022.02.001){:target="_blank"}. _Structure_ *30*, 476-484 (2022).
 
Considering the size of the system we recommend in this case either the default `water refinement` or the `coarse-grained refinement`.
 
Connect to the [HADDOCK2.4 refinement interface](https://wenmr.science.uu.nl/haddock2.4/refinement/1){:target="_blank"} of the HADDOCK web server.

* **Step 1:** Define a name for your refinement run, e.g. *PolIII-core-C82-C34-wHTH3*.

* **Step 2:** Input the PDB file of the complex.

<a class="prompt prompt-info">
PDB structure to be refined ? -> <i>PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb</i> (or the name of the complex you saved from VIAMD with "Save fitted PDB")
</a>

* **Step 3:** Choose the refinement protocol

<a class="prompt prompt-info">
What protocol do you want to use? -> Coarse-grained refinement
</a>

Considering the size of the system, the coarse-grained refinement is much more efficient in this case.

<a class="prompt prompt-info">
Click on Next
</a>

The server will process the PDB files and recognize the number of chains and their type.

__Note__: Because of the size of the system, these refinement runs take quite some time to complete: about 2 hours for the coarse-grained refinement
and about 10 hours for the water refinement. **We therefore recommend to skip the submission step below and to proceed with the analysis of the pre-calculated runs.**

* **Step 4:** Submission

<a class="prompt prompt-info">
As nothing need to be changed further click on Submit
</a>

__Note__: The refinement interface allows to refine complexes consisting of various number of chains, but also single molecules. Also an ensemble of conformations can be submitted.


The result page of such a refinement can be found:

* default water refinement [**here**](https://wenmr.science.uu.nl/haddock2.4/result/4242424242/797710-PolIII-core-C82-C34-wHTH3){:target="_blank"}.
* coarse-grained refinement [**here**](https://wenmr.science.uu.nl/haddock2.4/result/4242424242/797712-PolIII-core-C82-C34-wHTH3-CG){:target="_blank"}.

<a class="prompt prompt-info">
Download the best model of your refinement run (or use the pre-calculated <i>PolIII-core-C82-C34-wHTH3-chimera-fitted-watref.pdb</i> or <i>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</i> from the <i>cryo-EM</i> directory).
</a>

HADDOCK does not write the refined model in the position of the input model in the cryo-EM map: it is placed away from the density.
We will therefore first superimpose the refined model onto the model we fitted into the map, and then optimize its fit — all in VIAMD.

We will compare the refined model with the EM-fitted reference. Load both as model files in the Haddock tool and set the map:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b>, under <b>Model files</b>, click <b>Browse</b> and select (in the <code>cryo-EM</code> folder)
<b>PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb</b> and your refined model (e.g.
<b>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</b>), then click <b>Load files</b>. List the EM-fitted model
<b>first</b> so it becomes the reference.
</a>
<a class="prompt prompt-viamd">
Drag-and-drop <b>cryo-EM/PolIII_9A.mrc</b> onto the viewport (adopted as the Cryo-EM map) and set <b>Resolution (A)</b> to <b>9.0</b>.
Adjust the density isosurface level so you can see the structures inside; each model is shown as Cartoon coloured by chain.
</a>

Superimpose the refined model onto the fitted reference, then optimise its fit and read the correlation:

<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> click <b>Analyze all models</b>. This fills the <b>RMSD chain A (A)</b> column (chain-A C-alpha
superposition to the first model) and the <b>Map correlation</b> column for every model in the Models table.
</a>
<a class="prompt prompt-viamd">
To bring the refined model onto the reference, show it (click its row or use <b>Show</b>) and click
<b>Align shown model to reference</b> (this moves it onto the first model by chain-A C-alpha atoms). Then click
<b>Apply best fit</b> to locally fit it into the map and read its Map correlation.
</a>

For comparison, read the Map correlation of the unrefined model directly from the Models table (it is scored at its current
position by <b>Analyze all models</b>, without being moved).

<a class="prompt prompt-question">
How do the correlation coefficients of the unrefined and refined models compare?
</a>

<details style="background-color:#DAE4E7"><summary>Compare the correlation coefficients for the various models:
</summary>
<br>
<p>In VIAMD, the <b>Map correlation</b> column gives very similar high values for all three models:</p>
<pre>
     PolIII-core-C82-C34-wHTH3-chimera-fitted.pdb       (unrefined)
     PolIII-core-C82-C34-wHTH3-chimera-fitted-watref.pdb (water-refined)
     PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb  (coarse-grained refined)
</pre>
<p>The correlation with the cryo-EM map stays high after refinement, with the coarse-grained refined model marginally the
best. In other words, the refinement does not degrade the fit to the map while (as we check next) it removes the interface
clashes.</p>
<br>
</details>
<br>

The aim of the refinement was to remove the clashes at the interface between the core and C82+C34wHTH3.
To check if it was successful, repeat the clash analysis, this time between the core (chain A) and C82+C34wHTH3 (chains B and E)
within the same model, first for the unrefined model and then for the refined one:

<a class="prompt prompt-viamd">
In <b>Haddock Setup</b> set <b>Fixed chains</b> to <code>A</code> and <b>Moving chains</b> to <code>B E</code>.
</a>
<a class="prompt prompt-viamd">
Click the unrefined model's row in the Models table to show it and note the number of rows in the <b>Clashes</b> tab (it is
recomputed automatically for the shown model). Then click the refined model's row and read the Clashes tab again.
</a>

<a class="prompt prompt-question">
How many clashes are there between the core and C82+C34wHTH3 before and after refinement? Was the refinement successful?
</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<p>The unrefined EM-fitted model has on the order of <b>~435</b> clashes between the core and C82+C34wHTH3 — the Clashes tab
lists a long set of overlapping atom pairs (the original ChimeraX analysis reports ~445 for the same model). After
refinement there are essentially none left: the <b>water-refined</b> model shows <b>0</b> clashes and the
<b>coarse-grained-refined</b> model only <b>~1</b> (ChimeraX reports 0 and 2 respectively). The refinement thus removed the
interface clashes while keeping the correlation with the cryo-EM map high. Note that VIAMD's clash criterion applies the
hydrogen-bond allowance to the donor hydrogen as well, so the interface hydrogen bonds and salt bridges formed during
refinement are correctly <b>not</b> counted as clashes.</p>
</details>
<br>


<hr>
### Checking the agreement of the refined cryo-EM fitted models with the cross-links

Let's now check if the EM-fitted model of core+C82+C34wHTH3 fits the two cross-links we have between those domains.
Load the refined model and the cross-link restraints into VIAMD:

<a class="prompt prompt-viamd">
Drag-and-drop <b>cryo-EM/PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</b> onto the viewport.
</a>
<a class="prompt prompt-viamd">
In <b>Haddock Setup</b> → <b>Restraints</b>, click <b>Browse restraints</b> and load the cross-link table
<b>restraints/xlinks-all-core-C82-C34-wHTH1-wHTH2-C31-K91-K111.tbl</b>.
</a>
<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> open the <b>Restraints</b> tab.
</a>

The two cross-links of interest are the core–C82 pairs:

<pre style="background-color:#DAE4E7">
B:472 CB  —  A:5394 CB
B:520 CB  —  A:5394 CB
</pre>

The Restraints tab lists each restraint with its current distance and flags it **satisfied (green)** or **violated (red)**;
the lines are drawn in the viewport. The reported distances are the Euclidian CB–CB distances.

<a class="prompt prompt-info">
Inspect the two core–C82 cross-link distances.
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which one(s) is(are) not satisfied?
</a>

<details style="background-color:#DAE4E7"><summary><b>See answer:</b>
</summary>
<br>
<p>Both cross-links are violated, but especially the one between core residue 5394  and C82 residue 472 (~70Å!).
The EM fitting solution for C82+C34wHTH3 was well defined according to PowerFit. There seems thus to be discrepancy between the EM and MS data.
Another explanation could be conformational changes in the structures that are not accounted for in our modelling.</p>
<br>
</details>

<hr>
#### Checkpoint: the cross-link check as a VIAMD workspace

<a class="prompt prompt-viamd">
Drag-and-drop <b>viamd/crosslink-checkpoint.via</b> onto VIAMD. It loads the HADDOCK-refined cryo-EM fitted model
(<code>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</code>) with the cross-link restraint table loaded, so the two
core–C82 cross-links are listed (and drawn) in <b>Haddock Analysis → Restraints</b>.
</a>


<hr>
### Setting up the full docking run using the cryo-EM fitted and refined core and C82 domains

We will setup a docking run to model the full complex including some information about the C31 cross-links and the missing two first wHTH domains of C34. For this we will use the PowerFit/VIAMD, HADDOCK-refined structure (Core+C82+C34wHTH3) which we have generated as starting point. We will fix those domains in their original positions for the initial rigid-body docking stage and dock the two missing C34 wHTH domains including fragments of C31 for which we have cross-links.

Connect to the [HADDOCK2.4 interface](https://wenmr.science.uu.nl/haddock2.4/submit/1){:target="_blank"} of the HADDOCK web server.



#### Submission of structures

* **Step 1:** Define a name for your docking run, e.g. *RPolIII-EMfit-C34-wHTH1-wHTH2-C31-xlinks*.

* **Step 2:** Define the number of molecules -> *7*.

* **Step 3:** Input the first PDB file.

<a class="prompt prompt-info">
Which chain of the structure must be used? -> A
</a>
<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the cryo-EM directory <i>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</i>
</a>
<a class="prompt prompt-info">
What kind of molecule are you docking? -> Protein-Nucleic acid
</a>
<a class="prompt prompt-info">
Do you want to coarse-grain your molecule? -> turn on   (this turns it on for all molecules)
</a>
<a class="prompt prompt-info">
Fix molecule at its original position during it0? -> turn on
</a>


* **Step 4:** Input the second PDB file.

<a class="prompt prompt-info">
Which chain of the structure must be used? -> B
</a>
<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the cryo-EM directory <i>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</i>
</a>
<a class="prompt prompt-info">
Fix molecule at its original position during it0? -> turn on
</a>


* **Step 5:** Input the third PDB file.

<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the input-pdbs directory <i>C_C34_wHTH1-alphafold.pdb</i>
</a>


* **Step 6:** Input the fourth PDB file.

<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the input-pdbs directory <i>D_C34_wHTH2-alphafold.pdb</i>
</a>


* **Step 7:** Input the fifth PDB file.

<a class="prompt prompt-info">
Which chain of the structure must be used? -> E
</a>
<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the cryo-EM directory <i>PolIII-core-C82-C34-wHTH3-chimera-fitted-CGref.pdb</i>
</a>
<a class="prompt prompt-info">
Fix molecule at its original position during it0? -> turn on
</a>


* **Step 8:** Input the sixth PDB file.

<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the input-pdbs directory <i>F_C31_alphafold-K91-peptide.pdb</i>
</a>


* **Step 9:** Input the seventh PDB file.

<a class="prompt prompt-info">
PDB structure to submit -> Browse and select from the input-pdbs directory <i>G_C31_alphafold-K111-peptide.pdb</i>
</a>


* **Step 10:** Go to the next page.

<a class="prompt prompt-info">
Click on the "Next" button at the bottom left of the interface.
</a>


<br>
#### Definition of restraints

If everything went well, the interface window should have updated itself and it should show the list of residues for the various molecules.

* **Step 11:** Instead of specifying active and passive residues, we will supply restraint files to HADDOCK. 
No further action is required in this page:

<a class="prompt prompt-info">
Click on the "Next" button at the bottom of the <b>Input parameters</b> window
</a>

This proceeds to the **Distance Restraint** menu of the **Docking Parameters** window.

* **Step 12:** Upload the cross-link restraints file. Here we define the cross-links and connectivity restraints as unambiguous restraints so that all restraints will be used. If we were to define those as ambiguous, by default, for each model generated 50% of the restraints would be randomly deleted. We don't want this option here as we should have already identified problematic (false positive) restraints with DISVIS.

<a class="prompt prompt-info">
You can supply a HADDOCK restraints TBL file with restraints that will always be enforced (unambiguous restraints) -> Browse and select <i>restraints-combined.tbl</i>
</a>



<br>
#### Other docking settings and job submission

In  the same page as where restraints are provided you can modify a large number of docking settings.

* **Step 13:** Unfold the **sampling parameters** menu.

Here you can change the number of models that will be calculated, the default being 1000/200/200 for the three stages of HADDOCK (see [HADDOCK General Concepts](#haddock-general-concepts)). When docking multiple subunits, depending on the amount of information available to guide the docking, it is recommended to increase the sampling. For this tutorial we will use 2000/200/200 (but if you are using course accounts, this will be automatically downsampled to 250/50/50). 

<a class="prompt prompt-info">
Number of structures for rigid body docking -> 2000
</a>

<a class="prompt prompt-info">
Number of structures for semi-flexible refinement -> 200
</a>

<a class="prompt prompt-info">
Number of structures for the final refinement -> 200
</a>

<a class="prompt prompt-info">
Number of structures to analyze -> 200
</a>

When docking only with  interface information (i.e. no specific distances), we are systematically sampling the 180 degrees rotated solutions for each interface, minimizing the rotated solution and keeping the best of the two in terms of HADDOCK score. Since here we are using rather specific distance restraints, we can turn off this option to save time.

<a class="prompt prompt-info">
Sample 180 degrees rotated solutions during rigid body EM -> turn off
</a>

* **Step 14:** Unfold the **clustering parameters** menu.

The default clustering method is the Fraction of Common Contacts (FCC). Since we are dealing with multiple interfaces, to have a better discrimination of solutions we will increase the cutoff to 0.75.

<a class="prompt prompt-info">
Cutoff for clustering -> 0.75
</a>


__Note__: Because of the size of the system, this docking run takes quite some time to complete: about 7 hours in total.
**We therefore recommend to skip the submission step below and to proceed with the analysis of the pre-calculated run.**

* **Step 15:** Submission.

We are now ready to submit the docking run. Scroll to the bottom of the page.

<a class="prompt prompt-info">
Click on the "Submit" button at the bottom left of the interface.
</a>


Upon submission you will be presented with a web page which also contains a link to the haddockparameter file (containing all the parameters of the run) as well as some information about the status of the run.

Your run will first be queued but eventually its status will change to "Running" with the page showing the progress of the calculations.
The page will automatically refresh and the results will appear upon completion (which can take between 1/2 hour to
several hours depending on the size of your system and the load of the server). Since we are dealing here with a large complex, 
the docking will take quite some time (about 7 hours). So be patient. You will be notified by email once your job has successfully completed.



<hr>
### First analysis of the docking results


Once your run has completed you will be presented with the result page. You can also access a pre-calculated run following the docking scenario just described from the following [**link**](https://wenmr.science.uu.nl/haddock2.4/result/4242424242/798370-RNA-PolIII-core-C82-C34-wHTHs-C31pept){:target="_blank"}.

<a class="prompt prompt-question">Inspect the result page</a>
<a class="prompt prompt-question">How many clusters are generated?</a>
<a class="prompt prompt-question">Consider the cluster scores and their standard deviations.</a>
<a class="prompt prompt-question">If there is more than one cluster, is  the top ranked cluster significantly better than the second one? (consider also the standard deviations).</a>

<details style="background-color:#DAE4E7"><summary><b>See solution:</b>
</summary>
<br>
<p>HADDOCK clustered 188 models into 2 clusters. The top-ranked cluster 1 (HADDOCK score -676.4 ± 15.3, Z-score -1.0)
is significantly better than cluster 2 (-500.7 ± 50.0, Z-score 1.0): the difference in score is much larger than the standard deviations.
Cluster 1 is also by far the most populated one, with 184 models, compared to only 4 for cluster 2.</p>
</details>
<br>


<hr>
### Visualisation of docked models

Let's now visualize the various clusters. Download all clusters at once and unpack the archive (the cluster representatives
`clusterX_1.pdb` are also provided in the `docking/RNA-PolIII-core-C82-C34-wHTHs-C31pept_summary` directory).

Load all cluster representatives (`clusterX_1.pdb`) as model files in VIAMD:

<a class="prompt prompt-viamd">
Analysis → Haddock → Setup. Under <b>Model files</b> click <b>Browse</b> and select all the
<b>cluster*_1.pdb</b> files (they are in the same folder; use multi-select), then click <b>Load files</b>.
</a>

Each loaded model is listed with a <b>Show</b> button and is shown as a Cartoon coloured by chain ID. Clicking a model's row
in the Models table (in <b>Haddock Analysis</b>) also shows it.

Let's superimpose all models on chain A (PolIII-core) of the first cluster to maximise the differences in the orientation of
the other chains:

<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> click <b>Analyze all models</b>. This fills the <b>RMSD chain A (A)</b> column — the chain-A
C-alpha superposition of each model to the first model (the reference). To physically move a model onto the reference,
show it and click <b>Align shown model to reference</b> in <b>Haddock Setup</b>.
</a>

Be patient as, given the size of the system, this might take a bit of time.

<a class="prompt prompt-question">
Examine the various clusters. Compare the orientation of each domain (C82,C34 and the C31 peptides). 
How does their orientation differ between the various clusters?
</a>

__Reminder:__ Chain A corresponds to PolIII-core, B to C82, C to C34 wHTH1, D to C34 wHTH2, E to C34 wHTH3 and F and G to C31.
VIAMD assigns its own per-chain colour palette, drawing each chain in its own colour.

<details style="background-color:#DAE4E7"><summary><b>See the superimposed clusters:</b>
</summary>
_[VIAMD snapshot to be added]_
</details>
<br>
<br>

<a class="prompt prompt-question">
Which domain is the best defined over the various clusters?
</a>

<a class="prompt prompt-question">
Which domain is the worst defined over the various clusters?
</a>


<hr>
### Satisfaction of cross-link restraints

Let's now check if the solutions actually fit the cross-links we defined.
Load the model you want to analyze (e.g. the best model of the top ranking cluster, `cluster1_1.pdb`) and the cross-link
restraints file into VIAMD:

<a class="prompt prompt-viamd">
Drag-and-drop <b>docking/RNA-PolIII-core-C82-C34-wHTHs-C31pept_summary/cluster1_1.pdb</b> onto the viewport.
</a>
<a class="prompt prompt-viamd">
In <b>Haddock Setup</b> → <b>Restraints</b> click <b>Browse restraints</b> and load
<b>restraints/xlinks-all-core-C82-C34-wHTH1-wHTH2-C31-K91-K111.tbl</b>.
</a>
<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> open the <b>Restraints</b> tab.
</a>

The Restraints tab lists **every** cross-link together with its current distance and flags each **satisfied (green)** or
**violated (red)** against its upper limit (30 Å here); the lines are drawn in the viewport. The distances are the
Euclidian CB–CB distances. In the subsections below, focus on the restraints involving the chains /
residues of each domain.


#### Analysing the cross-links defining the position of the C82 domain

Focus on the restraints involving C82 (chain B). These are the CB–CB pairs:

<pre style="background-color:#DAE4E7">
B:50  — F:91
B:472 — A:5394
B:520 — A:5394
B:520 — D:135
B:520 — D:138
B:520 — D:141
B:605 — F:91
B:612 — G:111
</pre>

<a class="prompt prompt-info">
Inspect the various cross-link distances for these pairs in the Restraints tab (violated ones are red, satisfied ones green).
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which ones are not satisfied?
</a>

<details style="background-color:#DAE4E7"><summary><b>See answer:</b>
</summary>
<br>
<p>Not all cross-links are satisfied (upper limit of 30Å). As already seen for the PowerFit-refined model, the two cross-links between C82 and the core are violated:
the one between resid 472 of C82 and resid 5394 of the core heavily (~65Å), the one with resid 520 of C82 less (~36Å).
This might be a false positive, or point to conformational changes not accounted for in our modelling.
It was not detected by DisVis because the analysis is only performed for a pair of domains, where it can be satisfied, while when considering all molecules and all cross-links it can not.</p>
<p>The cross-links between C82 and the C31 peptides (resid 50 and 612 of C82 with resid 91 of chain F and resid 111 of chain G, respectively) are found at the 30Å upper limit:
they are just satisfied, which indicates that they are pulling on the C31 peptides.</p>
</details>
<br>


#### Analysing the cross-links defining the position of the C34 wHTH1 domain

Focus on the restraints involving C34 wHTH1 (chain C). These are the CB–CB pairs:

<pre style="background-color:#DAE4E7">
C:62 — D:82
C:62 — D:83
C:62 — D:123
C:65 — D:82
C:65 — D:123
C:65 — D:126
C:65 — D:135
C:65 — A:5394
</pre>

<a class="prompt prompt-info">
Inspect the various cross-link distances for these pairs in the Restraints tab.
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which ones are not satisfied?
</a>


<details style="background-color:#DAE4E7"><summary><b>See answer:</b>
</summary>
<br>
<p>In the case of C34 wHTH1, all cross-links are satisfied.</p>
</details>
<br>


#### Analysing the cross-links defining the position of the C34 wHTH2 domain

Focus on the restraints involving C34 wHTH2 (chain D). These are the CB–CB pairs:

<pre style="background-color:#DAE4E7">
D:123 — A:5394
D:135 — B:520
D:138 — B:520
D:141 — B:520
</pre>

<a class="prompt prompt-info">
Inspect the various cross-link distances for these pairs in the Restraints tab.
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which ones are not satisfied?
</a>


<details style="background-color:#DAE4E7"><summary><b>See answer:</b>
</summary>
<br>
<p>In the case of C34 wHTH2, all cross-links are satisfied, but the one between resid 123 of wHTH2 and resid 5394 of the core is at the 30Å upper limit.</p>
</details>
<br>


#### Analysing the cross-links defining the position of the C31 peptides

Focus on the restraints involving the C31 peptides (chains F and G). These are the CB–CB pairs:

<pre style="background-color:#DAE4E7">
F:91  — A:1458
F:91  — A:3402
F:91  — A:4206
F:91  — A:4359
F:91  — A:4361
F:91  — B:50
F:91  — B:605
G:111 — B:612
G:111 — A:1458
G:111 — A:3514
</pre>

<a class="prompt prompt-info">
Inspect the various cross-link distances for these pairs in the Restraints tab.
</a>

<a class="prompt prompt-question">
Is the model satisfying the cross-link restraints?
</a>

<a class="prompt prompt-question">
If not, which ones are not satisfied?
</a>

<details style="background-color:#DAE4E7"><summary><b>See answer:</b>
</summary>
<br>
<p>All cross-links are satisfied, but three of them are at the 30Å upper limit: resid 91 of chain F with resid 1458 of the core and with resid 50 of C82, and resid 111 of chain G with resid 612 of C82.</p>
</details>
<br>

<hr>
#### Checkpoint: the docking analysis as a VIAMD workspace

<a class="prompt prompt-viamd">
Drag-and-drop <b>viamd/docking-checkpoint.via</b> onto VIAMD. It loads the two cluster representatives
(<code>cluster1_1.pdb</code> and <code>cluster2_1.pdb</code>) as model files with the best model shown, the 9Å cryo-EM map
(the docked complex is in the map frame, so <b>Analyze all models</b> can also report the map correlation), and the cross-link
restraint table loaded, so you can read every cross-link's satisfaction in <b>Haddock Analysis → Restraints</b>.
</a>


<hr>
### Fitting the docking models into low resolution cryo-EM maps

We will now fit the models we obtained into the unpublished 9Å resolution cryo-EM map for the RNA Polymerase III apo state.
For this we will use **VIAMD's Haddock tool**.

Load the cryo-EM map, set the resolution, and load the cluster representatives as model files:

<a class="prompt prompt-viamd">
Drag-and-drop <b>cryo-EM/PolIII_9A.mrc</b> onto the viewport (adopted as the Cryo-EM map). In <b>Haddock Setup</b> set
<b>Resolution (A)</b> to <b>9.0</b>.
</a>
<a class="prompt prompt-viamd">
Under <b>Model files</b> click <b>Browse</b> and select all the <b>cluster*_1.pdb</b> files from the
<code>docking/RNA-PolIII-core-C82-C34-wHTHs-C31pept_summary</code> directory, then click <b>Load files</b>.
</a>

Each model is shown as a Cartoon coloured by chain. To see the structures inside the density, **adjust the density isosurface
level** in the volume controls (higher shrinks the envelope; lower reveals map noise) — this replaces making the density
transparent.

Since the core and C82 were kept fixed in their EM-fitted positions during the docking, the docking models are already placed
in the map. We therefore only need to read the correlation and locally optimise the fit, without a global search:

<a class="prompt prompt-viamd">
In <b>Haddock Analysis</b> click <b>Analyze all models</b>. Read the <b>Map correlation</b> column for every cluster
representative (VIAMD's own simulated-map cross-correlation at 9 Å). You can also read the <b>HADDOCK score</b> column (from
the model's REMARK block).
</a>
<a class="prompt prompt-viamd">
To locally optimise a given model, click its row to show it and click <b>Apply best fit</b>; re-read its Map correlation.
Use <b>Reset</b> to undo. Clicking each row lets you compare how each cluster fits the map.
</a>

<a class="prompt prompt-question">
Which model gives the best fit to the EM map?
</a>

<a class="prompt prompt-question">
What is the best correlation coefficient obtained?
</a>


<details style="background-color:#DAE4E7"><summary><b>See the best model fit into the EM map:</b>
</summary>
_[VIAMD snapshot to be added]_
<br>
<p>cluster1_1 gives the best fit to the map, but the <b>Map correlation</b> column ranks all the clusters very close together:
the fit to the map alone does not discriminate between the clusters. Looking at the models in the density, C82 and the C34
wHTH3 domain nicely fit into the density. The other two C34 domains are found in a region where some density only starts to
appear when lowering the isosurface level, which might indicate some disorder / conformational variability.</p>
</details>
<br>
<br>


<hr><hr>
## Conclusions

We have demonstrated the use of cross-linking data from mass spectrometry for guiding the docking process in HADDOCK, with all
local analysis and visualisation performed in VIAMD's Haddock tool.
The results show that it is not straightforward to satisfy all cross-links.
In the original work of [Ferber et al. 2016](https://www.nature.com/articles/nmeth.3838){:target="_blank"} from which the cross-links were taken, many 
cross-links remained violated. See for example Suppl. Table 5 in  the corresponding [supplementary material](https://media.nature.com/original/nature-assets/nmeth/journal/v13/n6/extref/nmeth.3838-S1.pdf){:target="_blank"}. It is also possible that the cross-linking experiments might have captured transient or non-native interactions.

Our modelling here was based partially on models (from AlphaFold), which brings another level of complexity. Clearly some domains show much
more variability in their positions, which might explain why they are not seen in the cryo-EM density.

Using the cryo-EM data to pre-orient molecules prior to docking helps in the modelling of this complex system.


<hr><hr>
## Congratulations!

Thank you for following this tutorial. If you have any questions or suggestions, feel free to contact us via email, or post your question to
our [HADDOCK forum](https://ask.bioexcel.eu/c/haddock){:target="_blank"} hosted by the
[<img width="70" src="/images/Bioexcel_logo.png">](https://bioexcel.eu){:target="_blank"} Center of Excellence for Computational Biomolecular Research.

[link-cns]: http://cns-online.org/v1.3/ "CNS online"
[link-viamd]: https://github.com/scanberg/viamd "VIAMD"
[link-disvis]: https://github.com/haddocking/disvis "DisVis GitHub repository"
[link-disvis-web]: https://wenmr.science.uu.nl/disvis "DisVis web server"
[link-disvis-submit]: https://wenmr.science.uu.nl/disvis "DisVis submission"
[link-disvis-register]: https://wenmr.science.uu.nl/registration "DisVis registration"

[link-haddock]: https://bonvinlab.org/software/haddock2.2 "HADDOCK 2.2"
[link-haddock-web]: https://wenmr.science.uu.nl/haddock2.4/ "HADDOCK 2.4 webserver"
[link-haddock-easy]: https://alcazar.science.uu.nl/services/HADDOCK2.2/haddockserver-easy.html "HADDOCK2.2 webserver easy interface"
[link-haddock-expert]: https://alcazar.science.uu.nl/services/HADDOCK2.2/haddockserver-expert.html "HADDOCK2.2 webserver expert interface"
[link-haddock-register]: https://wenmr.science.uu.nl/auth/register/"HADDOCK web server registration"
[link-molprobity]: https://molprobity.lbl.gov "MolProbity"
[link-powerfit]: https://github.com/haddocking/powerfit "PowerFit"
[link-powerfit-web]: https://wenmr.science.uu.nl/powerfit "PowerFit web server"
[link-powerfit-submit]: https://wenmr.science.uu.nl/powerfit "PowerFit submission"
[link-powerfit-help]: https://www.bonvinlab.org/powerfit/manual.html#using-the-webservice "PowerFit manual"







