# WaweDock

Open-source molecular docking workbench for Windows: protein preparation, ligand preparation,
AutoDock Vina docking, interactive 3D visualisation and result analysis.
Architecture and roadmap: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).
User instructions: [docs/help-guide.md](docs/help-guide.md).

## Start

* **Desktop shortcut** `WaweDock` (also `WaweDock.lnk` in this folder), or
* from PowerShell:

```powershell
cd "D:\Tools\WaweDock"
.\.venv\Scripts\Activate.ps1
python -m mds
```

For a source checkout, `WaweDock.cmd` also launches from its own folder without
activating the environment or relying on an old shortcut working directory.

Startup logs are created **before** importing the GUI and chemistry libraries.
If startup raises an exception, a Windows error dialog identifies the problem and
the diagnostic report at `%LOCALAPPDATA%\WaweDock\WaweDock\logs\startup-error.txt`.
The same folder contains `mds.log`, windowed-launch console output and native crash
traces. If application data is unwritable, diagnostics use `%TEMP%\WaweDock\logs`.

Run `.\.venv\Scripts\python.exe -m mds --startup-check` to verify the main window,
3D viewer and the availability report using isolated settings. A usable protein
workspace can pass with chemistry unavailable. `--startup-check-full` additionally
requires the actual RDKit/Meeko backend and exits nonzero when it cannot load.
Neither check repairs missing/blocked dependencies or changes Windows security policy.

Windows Smart App Control can block an unsigned dependency even when the Python
code is correct. The observed failure was RDKit's `RDKitRDInchiLib` DLL. Its policy
event was `VerifiedAndReputableDesktop` (Code Integrity event 3077). Microsoft
[does not provide per-app Smart App Control exceptions](https://support.microsoft.com/en-us/windows/security/threat-malware-protection/smart-app-control-frequently-asked-questions).
A supported distribution needs trusted signatures/reputation for its native
libraries; signing only the outer executable does not ensure that its dependent
DLLs will load. See [Microsoft's signing guidance](https://learn.microsoft.com/en-us/windows/apps/develop/smart-app-control/code-signing-for-smart-app-control).
Optional chemistry is now checked in a separate local process. If it is missing,
blocked, crashes or times out, the application opens its protein workspace and
clearly disables ligand preparation, receptor PDBQT preparation, docking and
chemistry-dependent analysis. Protein viewing, selection, cleanup, diagnostics and
independently available PDBFixer/OpenMM repair operations remain usable. Project
saves preserve ligand/run data that the unavailable backend could not load. The
current machine passes the core startup check and correctly fails the full-feature
check while its RDKit DLL remains blocked; security settings are unchanged.

On Windows, WaweDock automatically adds itself to **Open with** on first launch,
for PDB/mmCIF and supported molecular ligand files. This works in the packaged
app and source/pip installations; it uses the installation's own executable or
Python environment, with no developer-machine paths. Existing default apps stay
unchanged. Reopening WaweDock repairs registration after moving its folder.

Right-click a supported file and choose **Open with > WaweDock** (it may first
appear under **Choose another app**). You can also launch directly with
`python -m mds "C:\path\protein.pdb"`. To repair registration manually, run
`python -m mds --register-file-associations`.

## Receptor checks

In **Prepare > Receptor Preparation**, use **Check Receptor** before preparing.
The read-only background check reviews the selected chains for incomplete backbone
atoms, chain breaks and alternate conformations, and describes water removal,
metal retention, excluded hetero groups/cofactors and the selected protonation pH.
Open **Window > Panels > Preparation Report** for full details. Changing preparation
options clears the previous check summary. The check does not rebuild atoms or
predict pKa; review the prepared receptor as well. Explicit-water retention is not
yet supported and is now rejected rather than silently ignored. Recognized cofactors
such as heme, NAD and FAD are rejected rather than silently removed because this
workflow does not parameterize their binding-site chemistry.

## Docking-box preview

The box preview follows manual centre/size edits and the selected co-crystal ligand.
The sidebar reports the number of heavy atoms outside the box, maximum overrun,
and minimum face clearance for an enclosed reference pose. Amber indicates a
warning and red a validation error; green means no reported issues. A reference
with less than 2 A face clearance gets an advisory, not an automatic box change.
Prepared ligands are checked by size, without treating their arbitrary starting
coordinates as binding-site poses. Without a positioned reference, the report
explicitly says containment was not checked.

## Molecular appearance defaults

New views use a **black viewport** and **sequence-spectrum proteins** (blue at the
low residue-number end, red at the high end). The rest of the app keeps its current
UI theme. Atom/HETATM deletion, cleanup, undo and redo preserve the current viewport
background, camera, representation and colour settings. The spectrum range is kept
across edits so deleting terminal residues does not recolour the remaining protein.
When editing switches from a visible prepared receptor to its source, its appearance
is carried over as well.

## Pose-by-pose review

In **Results & Analysis**, one row above the pose table holds these controls. Choose a
reference ligand, check **Lock**, and tick **Hide protein** under **Display**. Use **Fit**
once, then **◀ / ▶** (or **Alt+Left / Alt+Right**, or the pose
table) to browse. The position readout names the pose you are looking at —
`Pose 3 / 6 — caffeine #3 · -5.08 kcal/mol`. The reference keeps its coordinates and
stays visible; protein objects are hidden without deletion and return to their prior
visibility when unticked. **Keep camera**, also under **Display**, is on by default and
enforced while the reference is locked. Docked pose colours and representation carry across pose changes.
Navigation follows the current table sort/filter. Fit View never realigns atoms.

Receptor preparation offers each extracted co-crystal ligand as a reference
automatically. Any other ligand can be added on demand: right-click it in Project
Explorer and choose **Use as pose reference**, which adds it to the dropdown, locks
it, and switches to Results & Analysis. Its coordinates are not changed, and the
current docking pose cannot be used as its own reference. Until a reference exists,
the group says so rather than showing a dead dropdown. A reference whose object is
removed from the workspace drops out of the list.

The [one-job pose-review audit](docs/audits/2026-10-22-pose-review.md) records what
was exercised and the remaining RDKit-related integration-test limitation.

## Responsiveness

Box validation reuses unchanged protein/reference coordinates and ligand dimensions;
file rewrites and coordinate changes invalidate the cached values. Contact previews
run in the background. Rapid pose changes keep only the latest queued request, and
late results cannot replace the currently selected pose's contacts. Protein contact
geometry is cached, with spatial preprocessing and bounded distance blocks to avoid
large temporary arrays. These optimizations preserve the existing distance criteria.

Developers can reproduce the box/contact timings with
`python tools/benchmark_responsiveness.py` from a source checkout.

## Workspace controls

The molecular viewer occupies the main workspace, with a compact Project Explorer
on the left and Docking Setup on the right. Panels can be resized, closed, or
detached by dragging their title bars. Reopen panels through **Window > Panels**;
Preparation Report, Properties, Selection and Cleanup, Log and Jobs are
available on demand. **Window > Reset Layout** restores this arrangement.

Right-click a molecule directly in the viewer for representation, colour, labels,
hydrogen/water/ligand visibility and molecular operations. These controls apply to
the clicked structure immediately. Custom molecular and background colours use a
colour picker. Right-click empty space for background settings, camera reset and
**Show / Hide Structures**, which can restore a hidden molecule. Project Explorer
also retains its representation and colour menus. There is no Appearance sidebar.
Preparation, measurements and image export remain in the top-level menus.
Ligands and docking poses have **Color Options > Carbon Color** (preserves other
element colours) and **Solid Ligand Color**, with preset and custom colours plus
reset. For ligands embedded in a protein, use **Ligand Color Options** to colour
the bound ligands independently of the protein and waters. Selection remains
yellow until cleared, then the chosen ligand colours return.

Changing the viewport background (black, white, dark grey or a custom colour)
does not change the application's interface colours.

Single left-click selects one amino-acid residue or one water molecule;
double-click selects the whole protein (including modified amino acids) or all
waters in the clicked structure. Selection recolours the existing representation
opaque yellow without adding spheres or changing its size, including on prepared
read-only overlays. Deselecting restores the original colours. Shift/Ctrl-click
toggles additional residues. The Selection and Cleanup mode controls lasso and
expansion tools. Turning off
**Show Labels** removes molecular labels, including when nearby-residue display
is active; measurement labels remain until measurements are cleared.

Right-clicking preserves the current selection. **Select Clicked…** selects the
clicked atom, residue, chain or component; Shift/Ctrl-click and Alt-drag lasso still
work as before. **Delete Selected Atoms / Residues** edits the imported structure
and supports Undo/Redo. Prepared receptors and docking poses remain read-only.
Hydrogen, water and ligand visibility switches only change the view; they do not
remove atoms from the project or change docking inputs.

Docking Setup is a five-step workflow: **Receptor Preparation**, **Ligand
Preparation**, **Docking Box Configuration**, **Docking Execution**, and **Results
Review**. Click a step header to expand it; click it again to collapse it. Only one
step shows its detailed settings at a time, and changing steps preserves inputs.
Headers report completion, partial ligand preparation, invalid boxes, running
jobs, cancellation and failure from the current project state. The execution step
lists missing prerequisites; Review Results opens Results & Analysis.
Preparation and docking continue to run in background jobs.

Use the top-level **Prepare | Dock | Results & Analysis** switcher to change
workspaces. Results & Analysis places a searchable, numerically sortable pose
table beside the same molecular viewer, with a resizable divider. Selecting a row
shows its actual docking pose. Ctrl/Shift-select rows and open **Compare**
to compare their scores and RMSD metrics; **Scores** charts the best
score per ligand, and clicking a bar selects that pose. Contacts and ProLIF
interaction analysis remain available in the analysis tabs. The **Export** menu
provides CSV, Excel, SDF and a standalone HTML metrics report; exports include all
results regardless of the search filter. Workspace switching preserves the
viewer, camera and molecular selection, and restores the setup panel arrangement
when returning to Prepare or Dock. Workspace and splitter layouts are saved with
the session and named layouts. There is no bottom Results dock.

Use **View > Full Screen** for a molecular viewing mode with panels and toolbars
hidden. Press **Escape** to restore the previous layout and window state.
This redesign updates the saved layout version, so older dock arrangements reset
once; project files and molecular data are unaffected.

The redesign is being delivered in separate steps: (1) main workspace and layout,
(2) molecular viewer context menus, (3) docking workflow, (4) Results & Analysis
workspace, and (5) visual design consistency. Each step is committed and pushed
individually. The current implementation completes steps 1 through 4.

Technical hardening (step 6) prevents overlapping docking runs, keeps Run/Cancel
actions in sync with background jobs, and retains every pose in CSV, Excel and
SDF exports when optional reference RMSD values are unavailable. The application
UI colour scheme is unchanged.

## Typical workflow

1. **File ▸ Fetch from PDB** (e.g. `1HSG`) or **Open Structure** (PDB/mmCIF, or drag-and-drop).
   Entries too large for the fixed-width PDB format are released as mmCIF only, and the RCSB
   answers 404 for their `.pdb`. Those are downloaded as mmCIF and converted here, with no
   question asked and a window reporting each step; if the format genuinely cannot hold the
   entry, the mmCIF is loaded as it is.
2. **Docking Setup ▸ 1 Receptor ▸ Prepare Receptor** — waters removed, metals kept, missing atoms
   rebuilt, protonation at pH 7.4 (PDB2PQR/PROPKA), PDBQT built (Meeko). Every decision is listed in
   the *Preparation Report* tab.
3. **2 Ligands** — add SMILES or import SDF/MOL/MOL2/SMI/CSV → **Prepare Ligands** (RDKit 3D + MMFF,
   Meeko PDBQT, descriptors, stereo/ionisation warnings). *Redock co-crystal ligand* sets up a validation run.
4. **3 Binding site** — box from co-crystal ligand, residues, whole protein, or manual; drawn in 3D and validated.
5. **4 AutoDock Vina ▸ Run Docking** (F5) — runs in the background, cancellable.
6. **Results** — ranked poses (kcal/mol), RMSD to crystal pose when a reference exists, distance-based
   contact candidates, 3D pose view; export CSV / Excel / SDF. Every run folder contains `run.json`
   (versions, seeds, parameters, commands) for reproducibility.

## Dynamic interaction occupancy

**Analyse > Dynamic Interaction Occupancy** accepts a PDB file containing multiple `MODEL`/`ENDMDL`
blocks. It requires the ligand residue name and optionally accepts the ligand SMILES. Residue
interaction frequencies are aggregated across frames and exported as CSV and JSON. Classifications
are heuristic: persistent contacts are labelled `anchor`, mixed frequent contacts `hotspot`,
less frequent contacts `accessible`, and rare contacts `transient`.

This is post-processing of supplied PDB frames, not a molecular-dynamics simulation. It does not
calculate frame energies or predict measured affinity or hotspot status.

## Surface and cavity analysis

**Analyse > Surface and Cavity** estimates enclosed probe-accessible cavities for the loaded
protein structure using a 0.8 A default 3D grid and 1.4 A probe radius. It reports approximate
cavity volume, surface area, center and nearby residues, and exports CSV/JSON reports.

The result is a geometric grid estimate, not an exact solvent-excluded surface. It does not
include solvent dynamics, predict druggability or binding affinity, or replace crystallographic
cavity measurement.
7. **Results ▸ Interactions** (or **Analyse ▸ 2D Interaction Diagram**) classifies contacts
   for the selected pose (H-bond, hydrophobic, pi-stacking, salt bridge, metal coordination, ...)
   and draws a 2D interaction diagram, entirely offline. Three backends, chosen under
   **Analyse ▸ Interaction Backend** or automatically in this order:

   | Backend | Rules | Protonates | Water bridges | Needs |
   |---|---|---|---|---|
   | **PLIP** | distance and angle | yes, itself | yes | PLIP + Open Babel |
   | **ProLIF** | distance and angle | no, trusts the prepared receptor | no | Open Babel |
   | **Distance** | distance only | no | no | nothing, bundled |

   In 3D each contact is a dashed stick between the two atoms responsible, and the residues
   at the far ends are drawn as sticks and named, so a contact lands on atoms you can see
   rather than in the middle of a cartoon ribbon. Sticks, residues and names switch on and
   off separately.

   The diagram is drawn from the contacts themselves, so every backend produces one and it can
   never disagree with the residue table beside it: the ligand as a flat formula, one labelled
   bubble per contacting residue, and a coloured line from the exact ligand atom the backend
   held responsible. Hovering a line gives the residue, the interaction and the distance
   between the two reported ends. Where a bubble sits is not a measurement: it is placed on the
   side of the ligand its own contacts are on, which is as much as a flat picture can claim.

   The first two are GPL-licensed and so are optional extras (see below); the distance backend is
   bundled, so the packaged `.exe` reports geometric candidates rather than nothing at all. Every
   result says which backend produced it and carries that backend's caveat. One note on PLIP: its
   ligand charge rules cover guanidines but not amidines, so a benzamidine amidinium reads as two
   hydrogen bonds rather than a salt bridge.
8. **Results ▸ Pharmacophore** — turns the selected pose's classified interactions into a reusable
   3D query (see below), then scores every other pose by how much of it they reproduce.
9. **Results ▸ Consistency** — picks one trusted reference pose and reports how much of that
   binding mode every other pose reproduces: RMSD (or MCS RMSD across different ligands), kept/lost
   /gained interactions, pharmacophore feature recovery, centroid shift, long-axis angle and volume
   overlap, with a verdict per pose.
10. **Analyse ▸ Similarity & Clustering** — Tanimoto similarity on Morgan fingerprints and Butina
   clustering across the prepared ligands, with an optional reference compound to rank against.

## Interaction pharmacophores

In **Results & Analysis ▸ Pharmacophore**, select a pose and click **Derive from selected pose**.
Each classified interaction becomes a ligand-side feature at the position of the ligand atoms
responsible for it: an H-bond donor where the ligand donated, an aromatic ring at a stacked ring's
centroid, a positive ionisable where the ligand's cation sat. Van der Waals contacts are excluded —
ProLIF reports them across most of the interface, so they constrain nothing. Repeated contacts of
one type on the same atoms merge into a single feature listing every partner residue.

The feature types follow ProLIF's own ligand-side naming, so direction is preserved: `HBDonor`
means the *ligand* donates and the feature is a donor requirement, and `MetalDonor` means the
ligand *is* the metal, which needs a metal ion rather than a coordinating lone pair.

**Score all poses** reports, for each pose, how many features it satisfies. A feature counts as
satisfied when the pose offers compatible chemistry — from RDKit's own feature definitions, not
mere proximity — within the feature's tolerance. Positions are compared feature to feature, so a
ring requirement is matched against a candidate ring's centroid rather than its individual atoms.
Tolerances default to 1.2–1.3 Å for directional polar features and 1.6–1.8 Å for bulk
hydrophobic/aromatic contact; they are conventional values, not fitted ones.

The intended use is reference-led: derive from a crystal ligand's pose, then ask which docked poses
recover the known binding mode. **Show in 3D** draws each feature as a translucent sphere the size
of its own tolerance, and **Export JSON** writes the features with their provenance and caveat.

Recovery is a geometric score, never a predicted affinity or probability of activity. Nothing here
is fitted, weighted or trained: unlike commercial pharmacophore modules there is no activity data
to fit against, so a feature exists because an interaction was classified at those coordinates and
matching is an explicit distance test. A derived pharmacophore inherits every limitation of the
pose it came from. Deriving uses whichever backend the Interactions tab uses, and says which one;
scoring poses afterwards needs no backend at all.

Docking scores are predictions from Vina's empirical scoring function — not measured affinities.
Interaction types are geometric/chemical classifications of a predicted pose (PLIP, ProLIF or
distances), not experimentally verified interactions.

## Pose consistency

A docking score says a pose is favourable; it does not say the pose *binds the way the reference
does*. **Results & Analysis ▸ Consistency** answers that second question. Choose the reference
— the co-crystal ligand, or select any docked pose and press **Use selected pose** — then
**Compare all poses** (the **Axes** button switches individual axes off). Each pose is measured
along six independent axes:

| Axis | What it measures |
|---|---|
| **RMSD (Å)** | Symmetry-aware heavy-atom RMSD, measured where the poses sit. Blank when the ligand differs from the reference. |
| **MCS RMSD (Å)** | RMSD over the largest substructure the pose and reference share, so an analogue can be compared on the common scaffold. |
| **Interaction Tc** | Tanimoto over the `(residue, interaction type)` pairs the chosen backend classifies, with the reference contacts kept, lost and newly gained listed per pose. One backend is used for the reference and every pose in a comparison. |
| **Features** | How many of the reference's own pharmacophore features the pose reproduces within tolerance, matched only within their own kind. |
| **Centroid Δ / Axis °** | How far the pose sits from the reference and how its long axis differs. |
| **Volume (%) / USR** | Van der Waals volume overlap where the poses actually sit, and USR shape similarity of the conformers. |

Nothing is realigned. Every geometric number is measured between the coordinates as docked, because
a pose that matches only *after* being moved has not reproduced the binding mode.

Three details are deliberate. **USR is reported but kept out of the consensus**: it is built from
internal distances only, so it compares conformers and says nothing about placement — the volume
overlap carries the shape term instead. **The long-axis angle is blank for an isotropic ligand**,
where the two leading eigenvalues are nearly equal, the axis they span is arbitrary and any angle
from it would be noise. **A flip is reported separately from the score**, because a pose threaded
end-to-end backwards can keep most of the reference's contacts and still score respectably; the
`Flipped` verdict takes precedence so that it cannot hide behind a good consensus.

The consensus column and the verdicts (`Conserved`, `Partially conserved`, `Different`, `Flipped`,
`Outlier`) come from the weights and cut-offs shown in the column tooltips. **They are conventions
for ordering a long pose list, not a fitted or validated model** — no activity data was used to
choose them, and a different reasonable choice would move borderline poses between verdicts. The
individual columns are what should be quoted. Selecting a row shows that pose in 3D and lists its
kept, lost and gained contacts; **Export CSV** writes every axis with those lists spelled out.

The interaction axis needs a prepared receptor; without one it reports *why* it is unavailable
against every pose and the consensus is taken over the remaining axes, rather than silently scoring
zero. It runs on whichever backend is selected, including the bundled distance-based one. The shape and feature axes can be switched off for speed.

## Compare docking runs

**Analyse > Compare Docking Runs** compares two completed runs in the active project, ligand by
ligand. It reports pose counts, best scores, score deltas and top-pose RMSD where the required
inputs are compatible. Score deltas are shown only when engine, engine version, scoring function,
prepared receptor hash, docking box and ligand SMILES match. Pose RMSD is measured in-place (not
realigned) and requires the same prepared receptor, box and ligand chemistry. Runs created before
receptor hashes were recorded can still be inspected, but will not produce score deltas or pose
RMSD. Export the comparison table to CSV.

## Interactive structure editing

Opening a PDB or mmCIF displays all chains, waters, ligands, ions, hydrogens and alternate
locations. Cleanup happens only when requested; receptor preparation remains a separate step.

Use the **Selection and Cleanup** panel on the left:

- Choose atom, residue, chain, or component selection. Components select a hetero residue
  (such as a ligand or ion), or a protein chain.
- Click to select; Shift/Ctrl-click toggles additional components. **Alt-drag** draws a freehand
  lasso. **Shift+Alt-drag** adds to the selection. The lasso selects through the structure's depth;
  rotate the view or use a 3D radius to isolate a spatial region.
- Press **Delete**, use the viewport's right-click menu, or click **Delete selected atoms**.
  **Keep only selected** removes everything else. These operations change the structure files
  used by subsequent receptor preparation, with each revision stored in the project.
- Set a radius in Å and click **Select within radius of selection** to select around the chosen
  atoms in 3D. The selection mode determines whether hits expand to whole residues or chains.
- Cleanup can remove waters, HETATM components, non-protein ligands, or named chains. Enable
  **Retain selected atoms / components** to protect selected items during cleanup.
- **Undo/Redo** buttons and **Ctrl+Z / Ctrl+Y** reverse structural edits during the current session.
  Original imported files remain unchanged. After editing, prepare the receptor again before docking.

Prepared receptors and docking poses are analysis overlays. Click **Show imported structure for
editing** to return to the editable source after preparation.

## Validation (redocking)

```powershell
python -m mds --validate tests\data\1HSG.pdb MK1 "<SMILES>" out_dir
```

| Complex | Ligand | Top-pose RMSD to crystal |
|---|---|---|
| 3PTB trypsin | benzamidine (amidinium) | 0.37 Å |
| 1HSG HIV protease | indinavir, neutral input | 1.16 Å |
| 1HSG HIV protease | indinavir, simple pH 7.4 rules | 2.04 Å (borderline) |

## Optional: interaction analysis (PLIP, Open Babel)

Both angle-aware backends need Open Babel: ProLIF to build a chemically-correct protein model,
PLIP to protonate the complex and perceive its bonds. Open Babel and PLIP are GPL-2.0 licensed, so
they are optional extras, not core dependencies, and are **excluded from the packaged `.exe`** (see
Licensing below):

```powershell
pip install wawedock[plip]              # PLIP, the preferred backend
pip install wawedock[interactions]      # ProLIF, the second-choice backend
```

PLIP declares the PyPI `openbabel` distribution, which is a different package from the
`openbabel-wheel` used here. Install it alongside an existing Open Babel with:

```powershell
pip install --no-deps plip lxml
```

Without either, interaction analysis still runs on the bundled distance-based backend and says so,
rather than failing silently or faking a result.

## Tests

```powershell
pytest          # preparation, docking, interactions, GUI workflows and background jobs
```

## Installation profiles and Windows releases

The base Python installation provides the protein workspace. Chemistry and repair
backends are explicit extras:

```powershell
python -m pip install -e ".[docking,repair,dev]"  # full development environment
python -m pip install -e ".[repair,dev]"          # protein tools and supported repairs
```

Installing an extra does not override Windows trust decisions. When optional
chemistry cannot load, the existing window shows which tools are unavailable;
there are no simulated docking or repair results. Restart after changing installed
backends. Optional-backend tests are reported as skipped when their native library
cannot load; that is not a passing full scientific validation.

For a local development executable (not a public installer):

```powershell
$env:WAWEDOCK_BUILD_EDITION = "Protein"   # or Full
python -m PyInstaller --noconfirm wawedock.spec
```

**Protein** excludes RDKit, Meeko and associated docking-only packages from the
bundle and registers only PDB/mmCIF formats. **Full** includes docking dependencies
and enables their tools only after a successful capability check. Both reuse the
same UI, selection, viewer, project format and optional repair backend. Qt's Windows
baseline is Windows 10 1809 or later / Windows 11; these installer builds target
x64. See [Qt platform requirements](https://doc.qt.io/qt-6.10/supported-platforms.html).

Public installer builds must use a valid trusted code-signing certificate with a
private key in the current user's Windows certificate store, Windows SDK SignTool
and Inno Setup 6 on PATH:

```powershell
.\scripts\build_windows_release.ps1 -CertificateThumbprint YOUR_CERTIFICATE_THUMBPRINT -Edition Full
.\scripts\build_windows_release.ps1 -CertificateThumbprint YOUR_CERTIFICATE_THUMBPRINT -Edition Protein
```

Full builds first require a working chemistry backend and the real scientific/GUI
docking tests on the approved build host. The script then signs native EXE/DLL/PYD files that do not already have valid signatures,
verifies every native signature, launches the frozen executable outside the checkout
with the appropriate startup check, and then builds a signed installer/uninstaller.
A Full build cannot pass on protein-only fallback. The installer recipe refuses
unsigned direct builds. Signing credentials are not stored in the repository and
no certificate is created or trusted automatically. A self-signed certificate is
not a substitute for a certificate Windows trusts.

Setup installs per user and creates desktop/Start menu shortcuts and file
associations. Output names include the edition. Open Babel remains separate for
licensing reasons, so its interaction-analysis feature is not bundled.

**Verification boundary:** source/native protein-workspace behavior is tested on
this machine with Smart App Control unchanged. No production-signed installer or
clean-machine compatibility audit has been produced in this increment: a trusted
signing certificate is not installed here, and local PowerShell policy prevents
release-script execution. The script syntax is verified; its signing/build stages
require an approved build environment and were not executed here. No execution-policy
bypass is applied. The workflow refuses to build a public installer without signing
credentials. Before publishing, run the signed installers on
clean supported Windows systems with Smart App Control enabled; this code does
not claim compatibility with every architecture, driver or organisation policy.

Logs: `%LOCALAPPDATA%\WaweDock\WaweDock\logs\mds.log` (*Tools ▸ Open Log Folder*).
Logo source: `tools/make_logo.py`.

## Third-party components

AutoDock Vina (Apache-2.0), RDKit (BSD-3), Meeko (LGPL-2.1), Gemmi (MPL-2.0), PDB2PQR (BSD-3),
PROPKA (LGPL-2.1), ProLIF (Apache-2.0), 3Dmol.js (BSD-3),
PySide6/Qt (LGPL-3), CCP4 monomer library (LGPL-3).

**Licensing note:** Open Babel and PLIP (both GPL-2.0) are the only optional dependencies that
are GPL. They power protein bond-perception, protonation and interaction classification, and
nothing else. Bundling GPL code into a distributed executable would make that distribution
GPL-bound, so neither is included in `wawedock.spec` and both must be installed separately for
those backends to work from source.

## Protein health and repair

Open **Docking Setup > Receptor Preparation > Protein Health & Repair** for an asynchronous, read-only health check, issue navigation in the existing viewer and JSON report export. Checks include canonical heavy-atom completeness, within-segment backbone connectivity, broad geometry/overlap screens, alternate conformers and sequence-backed unmodelled regions. Existing structure colours, selection and preparation remain available.

**Repair Protein** now proposes selectable conformer choices, supported missing-atom rebuilding and opt-in hydrogen addition. Build a separate candidate, compare it with the original, then accept it after review. Existing coordinates and non-protein components are retained; Undo/Redo and PDB/mmCIF export with provenance are available. Install backends with `python -m pip install -e ".[repair]"`.

Sequence-backed internal short loops (up to 8 residues) can now be modelled locally with PDBFixer and restrained Amber14/OpenMM refinement. They are separate, opt-in computational hypotheses with independent geometry gates and fixed original coordinates; no MODELLER setup is needed. General refinement and statistical Ramachandran/rotamer validation are not provided. Read [coverage, repair workflow and scientific limits](docs/protein-health.md) before interpreting findings.
