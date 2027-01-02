# WaweDock User Guide

**Prepare a receptor, dock a set of ligands, and read the result.**

This guide describes WaweDock as it is now. Every menu path, panel name, button and
field below is spelled the way it appears in the application, and every picture was
taken from a real session: trypsin (PDB entry 3PTB) prepared, four ligands docked with
AutoDock Vina, and the contacts classified by the installed interaction backend.

---

## Contents

1. [Before you begin](#1-before-you-begin)
2. [The main window](#2-the-main-window)
3. [Start a project and load a protein](#3-start-a-project-and-load-a-protein)
4. [Look at the structure and clean it up](#4-look-at-the-structure-and-clean-it-up)
5. [Check and repair the protein](#5-check-and-repair-the-protein)
6. [Prepare the receptor](#6-prepare-the-receptor)
7. [Add and prepare ligands](#7-add-and-prepare-ligands)
8. [Choose the binding site and create the box](#8-choose-the-binding-site-and-create-the-box)
9. [Run docking](#9-run-docking)
10. [Review poses and scores](#10-review-poses-and-scores)
11. [Contacts and classified interactions](#11-contacts-and-classified-interactions)
12. [The 2D interaction diagram](#12-the-2d-interaction-diagram)
13. [PoseLab: rank poses against a reference](#13-poselab-rank-poses-against-a-reference)
14. [Other analyses](#14-other-analyses)
15. [Projects, windows and layouts](#15-projects-windows-and-layouts)
16. [Troubleshooting](#16-troubleshooting)
17. [Scientific interpretation](#17-scientific-interpretation)

---

## 1. Before you begin

Protein viewing, editing, cleanup and the health checks need nothing beyond WaweDock
itself. Ligand preparation, receptor PDBQT preparation, AutoDock Vina and the chemistry
analyses need the chemistry backend that ships with the full installation.

If a capability is missing, an amber band appears directly under the category strip and
says so: *Protein edition: ligand preparation and docking are not included*, or *Ligand
and docking tools are unavailable on this PC*. While the startup probe is still running
the band reads *Checking available ligand and docking tools...* and nothing is disabled
yet. Hover the band to see the reason the probe reported.

**Protein files WaweDock opens**

`.pdb`, `.ent`, `.cif`, `.mmcif`

**Ligand files WaweDock imports**

`.sdf`, `.mol`, `.mol2`, `.smi`, `.smiles`, `.csv`, `.txt`

---

## 2. The main window

![The WaweDock main window with a structure loaded](../mds/assets/help-images/help-main-window.png)

### The category strip

The five names under the menu bar are the screens of the application. Click one to go
to it:

| Category | What it is for |
|---|---|
| **Structure** | Load a protein, inspect it, and clean it up. |
| **Ligands** | Bring in ligands, draw them, and prepare them for docking. |
| **Docking** | Set the binding site, choose search settings, and run docking. |
| **Interactions** | Look at one pose at a time and the contacts it makes. |
| **PoseLab** | Rank docked compounds by how well they reproduce a reference binding mode. |

Under the strip, a band names the stage you are on and what it is for: **1 Prepare**,
**2 Dock**, **3 Review** or **PoseLab**. Structure and Ligands are both part of stage 1,
so moving between those two categories changes the step that is open, not the layout.

### The areas of the window

- **Viewer, centre.** The 3D view. It is one viewer shared by every screen, so a
  molecule you hide on one screen stays hidden on the next.
- **Project Explorer, left.** Proteins, Ligands, Docking Boxes and Docking Poses. The
  check box beside an item controls visibility, not membership: clearing it hides the
  object without deleting it. Right-click an item for its own commands, including
  **Use as pose reference**.
- **Docking Setup, right.** The five numbered steps, each with a badge, a title and a
  one-line status: **1 Receptor Preparation**, **2 Ligand Preparation**, **3 Docking Box
  Configuration**, **4 Docking Execution**, **5 Results Review**. Click a step header to
  open it; click it again to close it.
- **Status bar, bottom.** Messages on the left, the selection and the job state on the
  right.

### Panels you can open

**Window > Panels** lists every dock: Project Explorer, Docking Setup, Properties,
Selection and Cleanup, Preparation Report, Log, Jobs, and Prepare Receptor:
Diagnostics. Each entry is a check mark that shows or hides that panel.

---

## 3. Start a project and load a protein

### Create or open a project

1. Choose **File > New Project...** and pick a folder.
2. To come back to earlier work, choose **File > Open Project...** and select the
   project folder, or pick it from **File > Recent Projects**.
3. Save with **File > Save Project** (Ctrl+S).

A project folder keeps the original structure, edited revisions, the prepared receptor,
the ligands, the docking box, every run and its results together.

> **Note:** Reopening a project restores the receptor, the box and the docked poses, but
> not the prepared ligand files. Step 2 then reads *0/4 prepared*, and step 4 asks for
> them. Click **Prepare Ligands** again before docking.

### Load a protein

Any of these work:

1. **File > Open Structure...** (Ctrl+Shift+O), then choose a PDB or mmCIF file.
2. **File > Fetch from PDB...** (Ctrl+Shift+P), then type a four-character PDB ID such
   as `3PTB`.
3. Drag a PDB or mmCIF file onto the WaweDock window.

A fetch opens a floating window that reports each step and can be cancelled:

![The floating window shown while a structure is fetched from the RCSB PDB](../mds/assets/help-images/help-fetch.png)

Entries too large for the legacy PDB format are released by the RCSB as mmCIF only.
WaweDock looks for the PDB file first, and when there is none it downloads the mmCIF
file and converts it, without asking. The same window reports that, and both files are
kept in the project. The RCSB sends these files without a declared length, so the bar
shows activity rather than a percentage during the download.

The loaded structure is the **editable source**. Preparation later produces a second,
read-only object whose name ends in `(prepared)`. Use **Edit > Show Editable Structure**
to bring the source back for selection and editing.

---

## 4. Look at the structure and clean it up

![The Selection and Cleanup panel beside the Properties panel](../mds/assets/help-images/help-selection.png)

### Moving the view

- Drag to rotate, scroll to zoom, right-drag or two-finger drag to pan.
- **View > Reset Camera** (Home) frames everything visible.
- **View > Label Protein Residues** turns residue labels on and off.
- **View > Measure** takes a **Distance**, an **Angle** or a **Dihedral**; **Stop
  Measuring** leaves the mode and **Clear Measurements** removes what was measured.
- **View > Full Screen** (F11) hides the panels; Escape brings them back.
- **View > Theme** switches between **Light** and **Dark** (Ctrl+Shift+T toggles).
- **File > Export Image...** writes the current 3D view to a PNG file at three times
  screen resolution.
- Right-click inside the viewer for the display menu of the object under the pointer:
  **Protein Representation** or **Molecular Representation**, **Color Options**,
  **Background Settings**, **Show / Hide Structures**, and **Molecular Operations**,
  which holds **Show Hydrogens**, **Show Waters**, **Show Ligands**, **Show Ions** and
  **Show Labels**. Ions have their own switch, so a bound calcium or zinc can be taken
  out of the way of a pocket without hiding the ligands.

### Selecting atoms and residues

- **Left-click** selects a residue or a water.
- **Shift-click** or **Ctrl-click** adds to or removes from the selection.
- **Alt-drag** draws a lasso.
- **Double-click** selects a whole component.

The **Selection and Cleanup** panel (Window > Panels) works on the editable source
structure:

- **Select by** chooses what a click picks: Residues, Atoms, Chains or Components.
- **Expand to chain**, **Invert selection** and **Clear selection** act on the current
  selection.
- **Edit structure** holds **Delete** (remove the selected atoms) and **Keep** (remove
  everything else).
- **Spatial selection** takes a radius in Angstrom and **Nearby** adds everything within
  it.
- **Automatic cleanup** removes **Waters**, **HETATM** records or **Ligands** in one
  step, and can drop named chains.

### Editing the structure

Editing applies to the source structure only; prepared receptors and docked poses are
read-only. **Edit > Undo Structure Edit** (Ctrl+Z) and **Edit > Redo Structure Edit**
(Ctrl+Y) step through the edits.

**Edit > Copy Object** (Ctrl+C), **Copy as SMILES** and **Paste Structure** (Ctrl+V)
move structures between windows and other programs. **Edit > Show Residues Around
Ligand...** draws the residues around a chosen ligand, and **Edit > Clear Residue
Display** removes them again.

---

## 5. Check and repair the protein

Open **Prepare Receptor: Diagnostics** from **Window > Panels**, or click **Open
detailed diagnostics** in step 1.

![The Prepare Receptor: Diagnostics panel listing the issues found in 3PTB](../mds/assets/help-images/help-diagnostics.png)

1. **Check Protein** screens the structure and lists what it finds as errors, warnings
   and notes. It changes nothing.
2. Select an entry in **Current structure issues** to jump to it in the 3D view. **Show
   issue markers** draws the markers; **Show rebuilt atoms** shows atoms a repair added.
3. **Repair Protein** proposes corrections. Review them under **Proposed corrections**,
   then **Build selected repairs**, and **Use repaired structure** to adopt the result
   or **Export repaired structure** to write it out.
4. **Validate Structure** reports geometry quality for **All protein residues** or the
   **Viewer selection**. **Protein report** gives a consolidated summary and
   **Ramachandran plot** draws the backbone angles. **Export validation report** saves
   it.

> **Important:** The summary score is a roll-up of the screens for convenience, not a
> validated quality metric. Read the individual entries before acting on them.

---

## 6. Prepare the receptor

Open **1 Receptor Preparation** in Docking Setup.

![Step 1, Receptor Preparation, with its advanced settings open](../mds/assets/help-images/help-receptor.png)

1. Confirm the structure named at the top of the step is the one you mean.
2. Open **Advanced Settings** if you need to change any of these:
   - **Chains**: a comma-separated list such as `A,B`. Leave it empty for every chain.
   - **Keep metal ions**: on by default. Leave it on unless you have a reason not to.
   - **Retain binding-site waters**: keeps crystallographic waters near the co-crystal
     ligand instead of removing every water.
   - **Water cutoff**: how near, in Angstrom, a water has to be to count as a
     binding-site water.
   - **Protonation pH**: 7.4 by default.
3. Click **Validate only** to screen the structure without changing it. The result
   appears under the button.
4. Click **Prepare Receptor**. The button reads *Preparing Receptor...* while it runs.

When it finishes, the step reports the atom count and the number of warnings, a new
object whose name ends in `(prepared)` appears under Proteins, and the full list of
decisions is in the **Preparation Report** panel.

Preparation can remove bulk waters, keep the chains, metals and approved waters you
asked for, rebuild supported missing atoms, assign protonation at the chosen pH, extract
a co-crystal ligand, and write the PDBQT file docking needs.

> **Important:** A warning is not an error. It usually marks an assumption worth
> checking before you dock.

---

## 7. Add and prepare ligands

Open **2 Ligand Preparation**, or go to the **Ligands** category.

![Step 2, Ligand Preparation, with four ligands prepared](../mds/assets/help-images/help-ligands.png)

### Add ligands

- **SMILES...** opens a box for one SMILES string, optionally followed by a name, for
  example `CC(=O)Oc1ccccc1C(=O)O aspirin`. The same command is on the menu as **Build >
  Ligand from SMILES...**.
- **Import...** reads one or more ligand files (**File > Import Ligands...**, Ctrl+I).
- **Remove** takes the selected ligand out of the list.

Each ligand in the list carries a mark: a circle before preparation, a tick after it.
The step header counts them, for example *4/4 prepared*.

### Settings

**Advanced Settings** holds:

- **Ionisation**: *Keep input protonation*, or *Heuristic ionisation (acids, amines,
  amidines)*.
- **Input conformers**: how many 3D starting conformers to build per ligand, 1 to 20.
- **Random seed**: fixed so a repeat run builds the same conformers.

Click **Prepare Ligands**.

### Redocking the co-crystal ligand

Two buttons in this step use the crystal ligand as a control:

- **Redock co-crystal ligand** adds the crystal ligand, rebuilt in 3D from its chemistry
  rather than from its crystal coordinates, sets the box around it, and reports RMSD to
  the experimental pose after docking.
- **Validate by Redocking** fetches the ligand definition, rebuilds the receptor and
  docks independently, to test whether the crystal pose is reproduced. An RMSD below
  2 Angstrom is the conventional success criterion.

---

## 8. Choose the binding site and create the box

Open **3 Docking Box Configuration**, or go to the **Docking** category.

![Step 3, with the docking box drawn around the benzamidine site](../mds/assets/help-images/help-box.png)

Pick a **Method**:

| Method | Use it when |
|---|---|
| **Co-crystal ligand** | The structure came with a bound ligand that marks the site. |
| **Selected residues** | You know which residues line the pocket. |
| **Whole protein (blind docking)** | You have no site in mind. |
| **Manual** | You have centre and size numbers to type in. |

Then:

1. For **Co-crystal ligand**, choose the ligand in the **Ligand** list.
2. For **Selected residues**, type them in **Residues** as `chain:number`, separated by
   commas: `A:25, A:27, B:50`.
3. Set **Padding (Å)**, the margin added around the chosen atoms.
4. Click **Create Box**.
5. Check **Centre x/y/z** and **Size x/y/z (Å)**. Editing any of these six numbers moves
   or resizes the box directly and switches the method to Manual.

The box is drawn in the 3D view as soon as it exists. Its edge colour is chosen for
contrast against the protein in front of it, and a light sheet fills it, so the volume
is visible from any angle.

Under the fields, the step reports what the box contains: how many of the reference
ligand's heavy atoms are inside it, the smallest clearance to a face, and how many
receptor atoms are enclosed. Entries are marked as information, warning or error. An
error has to be resolved before docking; a warning is worth reading but does not block
the run.

---

## 9. Run docking

Open **4 Docking Execution**.

![Step 4, Docking Execution, with its advanced settings open](../mds/assets/help-images/help-run.png)

1. Set **Exhaustiveness**. Higher values search longer and more thoroughly.
2. Set **Number of poses** to keep per ligand.
3. Open **Advanced Settings** for **Scoring function** (*Vina* or *Vinardo*), **Energy
   range (kcal/mol)**, **CPU threads** and **Random seed**.
4. Read the readiness line. While anything is missing it begins *Before docking:* and
   names what to do.
5. Click **Run Docking**, or press **F5**, or choose **Docking > Run Docking (AutoDock
   Vina)**.

Docking starts only when all four of these hold: the receptor is prepared, at least one
ligand is prepared, a box exists, and the box has no errors.

The run happens in the background, so the window stays usable. Watch it in the **Jobs**
panel and read **Log** if something fails. **Cancel** in the step, or **Docking > Cancel
Docking**, stops the run.

---

## 10. Review poses and scores

When docking finishes, go to the **Interactions** category.

![The Interactions screen: ranked poses, the score chart, and the 3D view](../mds/assets/help-images/help-results.png)

The table lists every pose: **Ligand**, **Pose**, **Score (kcal/mol)**, **RMSD lb**,
**RMSD ub**, **RMSD to crystal (Å)** and **Conformer**. Click a column header to sort.
Select a row to show that pose in the 3D view.

Above the table:

- the **Search ligands, poses or scores...** box filters the rows, and the count beside
  it reads for example *20 / 20 poses*;
- **Focus review** hides the lower tabs so the table and the viewer get the space;
- **Export** writes **CSV**, **Excel**, **SDF** or an **HTML Report**, including poses
  the search is hiding;
- **Run Folder** opens the folder the run wrote.

The review bar under that holds:

- **◀** and **▶** (Alt+Left, Alt+Right) step through the poses in the order the table is
  showing, and the label reads, for example, *Pose 1 / 20: benzamidine #1 ·
  -6.02 kcal/mol*;
- **Reference compound** chooses the ligand to compare against, and **Lock reference**
  keeps it visible while you browse. Reference coordinates are never changed;
- **Display** holds **Keep camera** (on, and enforced while a reference is locked) and
  **Hide protein**;
- **Fit** frames the locked reference and the current pose together, without realigning
  anything.

An extracted co-crystal ligand is offered as the reference automatically. Any other
ligand can be made the reference: right-click it in Project Explorer and choose **Use as
pose reference**.

The lower half has three tabs: **Contacts**, **2D Diagram** and **Scores**. **Scores**
draws the best score per ligand; clicking a bar selects that pose.

> **RMSD:** RMSD to crystal is shown only when a reference pose exists. It measures
> agreement with that reference and is not evidence that a pose is biologically active.

---

## 11. Contacts and classified interactions

### The Contacts tab

![The Contacts tab, with the distance-based contact preview for the selected pose](../mds/assets/help-images/help-contacts.png)

**Contacts** lists the residues near the selected pose with the **Min. distance (Å)**
and the **Distance-based candidates** found at that range. It is a geometric preview:
a list of what is close enough to be worth looking at, with no chemistry applied.

### The classified interactions

The **2D Diagram** tab is where a pose is classified. Click **Analyse Interactions**;
the button names the backend it will use, for example *Analyse Interactions (PLIP)*.

![Classified contacts drawn in 3D, with the residues they land on](../mds/assets/help-images/help-interactions.png)

The result is one line per residue in the table, a coloured chip per interaction type
above it, and the same contacts drawn in the 3D view. Three check boxes control the 3D
view:

- **Show in 3D** draws each classified contact as a dashed stick between the two atoms
  responsible for it.
- **Residues** draws the contacting residues as sticks and names them, so a contact ends
  on atoms you can see rather than in the middle of a ribbon.
- **Labels** writes the interaction type and the distance at the middle of each stick.

The coloured chips are also filters: clearing one takes that interaction type out of the
3D view and the diagram without recomputing anything. **Save Image** writes the 3D view
at two or four times screen resolution, or the 2D diagram, to a PNG file.

### Choosing the backend

**Analyse > Interaction Backend** chooses what does the classifying:

| Backend | What it does |
|---|---|
| **Automatic (best installed)** | Uses the best backend installed here: PLIP, then ProLIF, then the bundled fallback. |
| **PLIP** | Distance and angle rules. Protonates the complex itself and reports water bridges. |
| **ProLIF** | Distance and angle rules, and the only backend that also reports van der Waals contacts. |
| **Distance-based (bundled)** | Geometric candidates from distances alone, with no angles and no protonation. Always available. |

A backend whose libraries are not installed is listed but disabled, with *(not
installed)* after its name.

---

## 12. The 2D interaction diagram

The lower pane of the **2D Diagram** tab draws the pose flat, with every classified
contact as a dashed line from the ligand atom it starts at to a circle naming the
residue it reaches.

![The 2D interaction diagram for the selected pose](../mds/assets/help-images/help-diagram.png)

What is measured and what is drawing:

- the residue, the interaction type, the ligand atom a contact starts at, and the
  distance in the tooltip all come from the backend;
- where a residue circle sits on the page does not. The circles are placed so they do
  not overlap, nothing more. Distance on the page is not distance in space.

The legend under the diagram names one entry per interaction family. The same diagram is
available for any pose from **Analyse > 2D Interaction Diagram**.

---

## 13. PoseLab: rank poses against a reference

PoseLab answers a different question from the Interactions screen. Interactions is for
looking at one pose; PoseLab measures every pose against a binding mode you trust and
ranks them. Nothing here replaces reading the poses.

![PoseLab, with every docked pose measured against the crystal pose of benzamidine](../mds/assets/help-images/help-poselab.png)

### Analyse

1. Choose the source: **Poses from this run**, or **Poses from files** with **Load
   poses...** for SDF, MOL or MOL2 files written by another docking program.
2. Choose the **Reference**: the co-crystal ligand, a pose from a file (**Load
   reference...**), or the pose selected in the results table (**Use selected pose**).
3. **Load example** fills the screen with four compounds docked against trypsin and
   measured against benzamidine's crystal pose, so the screen can be tried without data
   of your own.
4. Click **Compare all poses**.

Each row gets a **Verdict** (Conserved, Partially conserved, Different, Flipped or
Outlier) and a **Consensus** number, followed by the axes it was computed from: **RMSD
(Å)**, **MCS RMSD (Å)**, **MCS**, **Interaction Tc**, **Features**, **Centroid Δ (Å)**,
**Axis °**, **Volume (%)** and **USR**. Hover a column header for exactly what that axis
measures. **All axes** chooses which are computed, and **Export CSV** writes the table.

Select a row to see its radar plot and the reference contacts it kept, lost and gained.

> **Important:** The consensus weights and the verdict cut-offs are conventions for
> ordering the list, not a fitted model. Read the individual axes before drawing a
> conclusion, and note that USR is reported but deliberately left out of the consensus
> because it is position-independent.

### Pharmacophore

![The Pharmacophore tab, with the features derived from the reference pose](../mds/assets/help-images/help-pharmacophore.png)

**Derive from selected pose** turns the reference pose and its contacts into a feature
set: **Feature**, **Partner residue(s)** and **Tolerance (Å)**. **Score all poses** then
reports, per pose, how much of that set each one reproduces: **Recovery**, **Matched**
and **Missed features**. **Export JSON** writes the feature set out.

### Selected poses

This tab shows the poses you selected in the Interactions table side by side, with the
same columns as the results table.

---

## 14. Other analyses

- **Analyse > Docking Results** goes to the Interactions screen.
- **Analyse > Ligand Descriptors / Drug-likeness...** reports molecular weight, LogP,
  TPSA, hydrogen-bond counts, rotatable bonds and the Lipinski and Veber outcomes for
  the prepared ligands.
- **Analyse > 2D Interaction Diagram** draws the diagram for the selected pose.
- **Analyse > Dynamic Interaction Occupancy...** reports how often each residue is in
  contact across the frames of a multi-model PDB file.
- **Analyse > Surface and Cavity...** estimates enclosed cavities in the loaded structure
  and the residues lining them.
- **Analyse > Similarity & Clustering...** computes Morgan fingerprint Tanimoto
  similarity between the prepared ligands and clusters them.
- **Analyse > Compare Docking Runs...** compares two completed runs in the project. It
  reports per-ligand pose counts and best scores. A score difference is shown only when
  the engine, engine version, scoring function, prepared receptor, docking box and
  ligand chemistry all match; top-pose RMSD only when receptor, box and ligand match,
  and without realigning anything. The comparison exports as CSV.

---

## 15. Projects, windows and layouts

### Projects

- **File > Save Project** (Ctrl+S) saves the project.
- **File > Save Project As (copy)...** (Ctrl+Shift+S) writes a separate copy.
- **File > Archive Project (zip)...** writes a portable archive.
- **Tools > Open Project Folder** opens the folder in the file manager, and **Tools >
  Open Log Folder** opens the logs.

### Windows

**Window > New Window** (Ctrl+Shift+N) opens a second window with its own project,
viewer and jobs, which is how two structures are compared side by side. **Window > Open
Windows** lists them.

### Layouts

- **Window > Save Layout As...** names the current panel arrangement.
- **Window > Restore Layout** reopens a saved one, **Delete Layout** removes one, and
  **Reset Layout** returns to the default.
- Panels can be resized, closed, moved or pulled out of the window by their title bars,
  and reopened from **Window > Panels**.

---

## 16. Troubleshooting

| What you see | What to do |
|---|---|
| Ligand or docking commands are greyed out | Read the amber band under the category strip and hover it for the reason. Ligand preparation and docking need the chemistry backend. |
| **Run Docking** does nothing | Read the readiness line in step 4. It names what is still missing. |
| Step 2 says *0/4 prepared* after reopening a project | Prepared ligand files are not restored with a project. Click **Prepare Ligands** again. |
| Receptor preparation fails | Open **Preparation Report** and **Log**. Check that the file is valid and that the chains you named exist. |
| A ligand will not prepare | Check the SMILES or the file, the input protonation, the stereochemistry and any missing atoms. |
| The 3D view is empty | Press Home, or **View > Reset Camera**. If the viewer itself never appears, run the startup check below. |
| A green sphere sits in the pocket | It is a metal ion, coloured by element. Right-click the viewer and clear **Show Ions**. |
| A background job fails | Open **Jobs** and **Log**, then **Tools > Diagnostics > Run Job System Self-Test**. |
| Everything is slow during a run | Docking runs in the background. Lower **Exhaustiveness** or the **Number of poses**, or set **CPU threads** in step 4. |

### The startup check

From the installation folder:

```powershell
.\.venv\Scripts\python.exe -m mds --startup-check
```

It reports whether the application starts and whether the chemistry backend loaded.

---

## 17. Scientific interpretation

WaweDock is a research aid. It is not a clinical or diagnostic tool.

- Docking scores are empirical predictions in kcal/mol. They are not measured binding
  affinities.
- A score is not evidence of binding, efficacy, selectivity, toxicity or any biological
  activity.
- Contacts and classified interactions are calculated from predicted coordinates. They
  are candidates, not experimental observations.
- Protonation, tautomer choice, receptor repair, water handling and the box all change
  the answer. Record what you chose.
- PoseLab verdicts measure agreement with a reference pose, nothing more.
- Validate anything that matters by experiment, or by an independent computational
  method.
- For redocking validation, use a co-crystal ligand and a reference pose from the target
  structure itself.

**Help > Scientific Interpretation Notice** shows this reminder in the application, and
**Help > About WaweDock** lists the version and the libraries in use.
