"""Application controller: holds the docking workflow state and drives background jobs.

Panels never run science themselves; they call methods here and listen to the signals.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import QObject, QStandardPaths, Signal

from mds.chem import box as boxlib
from mds.chem.box import DockingBox
from mds.chem.contacts import Contact, cached_protein_atoms, pose_contacts
from mds.chem.interactions import InteractionResult
from mds.chem.ligand import LigandEntry, PreparedLigand, entry_from_smiles, read_ligands
from mds.chem.poses import fetch_ccd_template, reference_from_pdb_ligand
from mds.chem.receptor import HeteroResidue, ReceptorOptions, ReceptorResult, classify_hetero, read_structure
from mds.chem.report import PreparationError, Report
from mds.chem.workflow import DockingParameters, LigandOutcome, results_rows, write_csv
from mds.jobs.latest import LatestJobQueue
from mds.jobs import Job, JobRunner
from mds.jobs.science_jobs import (DockingJob, FetchPdbJob, InteractionJob, LigandPrepOutcome,
                                   PoseConsistencyJob, PrepareLigandsJob, PrepareReceptorJob,
                                   InspectReceptorJob, ContactsJob, SimilarityJob,
                                   RedockValidationJob, OccupancyJob, CompareRunsJob)
from mds.jobs.protein_health import CavityJob
from mds.project import Project

log = logging.getLogger("mds.controller")


class _ReferenceJob(Job):
    """Download the chemical definition of a co-crystal ligand and build the reference pose."""

    def __init__(self, hetero: HeteroResidue, cache: Path) -> None:
        self.hetero, self.cache = hetero, cache
        self.name = f"Reference ligand {hetero.name}"

    def run(self, ctx) -> tuple[Chem.Mol, Chem.Mol]:
        ctx.progress(20, "Fetching ligand definition from RCSB")
        template = fetch_ccd_template(self.hetero.name, self.cache)
        ref = reference_from_pdb_ligand(self.hetero.extracted_to, template)
        return template, ref


class Controller(QObject):
    chemistry_changed = Signal(object)
    project_changed = Signal()
    structure_loaded = Signal(str, str)         # object name, path
    fetch_started = Signal(int, str)            # job id, PDB ID: the window follows the job
    fetch_note = Signal(str, str)               # PDB ID, what had to be done to the entry
    structure_edited = Signal(str, str)         # object name, path (after delete/keep-only)
    hetero_found = Signal(list)                 # list[HeteroResidue]
    selection_changed = Signal(dict, str)       # detail, summary
    selection_cleared = Signal()
    selection_expand_requested = Signal()       # main window forwards to viewer
    selection_invert_requested = Signal()
    selection_mode_requested = Signal(str)
    selection_radius_requested = Signal(float)
    edit_history_changed = Signal(bool, bool)
    editing_view_requested = Signal()
    receptor_checked = Signal(object)           # read-only Report
    receptor_check_busy = Signal(bool)
    receptor_preparation_busy = Signal(bool)
    receptor_prepared = Signal(object)          # ReceptorResult
    redock_validation_busy = Signal(bool)
    redock_validation_ready = Signal(object)    # dict | None
    ligands_changed = Signal()
    ligands_prepared = Signal(object)           # LigandPrepOutcome
    preparation_failed = Signal(str, str)        # kind, message
    box_changed = Signal(object)                # DockingBox | None
    reference_changed = Signal(str)             # name or ""
    docking_started = Signal()
    docking_finished = Signal(list)             # list[LigandOutcome]
    contacts_ready = Signal(object, int, object)
    contacts_failed = Signal(object, int, str)
    interactions_started = Signal()
    interactions_ready = Signal(object, int, object)   # LigandOutcome, pose index, InteractionResult
    similarity_ready = Signal(object)            # SimilarityResult
    pharmacophore_matched = Signal(list)         # [(key, MatchResult), ...]
    consistency_busy = Signal(bool)
    consistency_ready = Signal(str, list)        # reference label, [(key, PoseConsistency), ...]
    occupancy_busy = Signal(bool)
    occupancy_ready = Signal(object)
    cavity_busy = Signal(bool)
    cavity_ready = Signal(object)
    run_comparison_busy = Signal(bool)
    run_comparison_ready = Signal(object)
    report = Signal(str, str)                   # title, text
    message = Signal(str)
    error = Signal(str, str)                    # title, text

    def __init__(self, runner: JobRunner, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.runner = runner
        self.chemistry = None
        self._chemistry_job = None
        self._contact_queue = LatestJobQueue(runner, self)
        self._box_geometry = boxlib.BoxGeometryCache()
        self.project: Project | None = None
        #: True when another window has this project open. Saving then keeps the
        #: previous project file under a timestamp, so neither window's work is
        #: replaced without trace.
        self.project_shared = False
        self.source_pdb: Path | None = None
        self.hetero: list[HeteroResidue] = []
        self.receptor: ReceptorResult | None = None
        self.entries: list[LigandEntry] = []
        self.prepared: list[PreparedLigand] = []
        self.ligand_options = {"ionize": "none", "n_conformers": 1, "seed": 42}
        self._box_ligand_path: Path | None = None
        self.box: DockingBox | None = None
        self.reference: Chem.Mol | None = None
        self.reference_name = ""
        self.params = DockingParameters(exhaustiveness=16)
        self.outcomes: list[LigandOutcome] = []
        self.run_dir: Path | None = None
        self._callbacks: dict[int, Callable[[object], None]] = {}
        self._docking_job: int | None = None
        self._receptor_prep_job: int | None = None
        self._ligand_prep_job: int | None = None
        self._receptor_check_job: int | None = None
        self._redock_validation_job: int | None = None
        self._interaction_job: int | None = None
        self._consistency_job: int | None = None
        self._occupancy_job: int | None = None
        self._cavity_job: int | None = None
        self._run_comparison_job: int | None = None
        self._cached_protein_rdkit = None             # (receptor_pdb path, RDKit Mol)
        self.selection: dict[str, list[dict]] = {}    # object_name -> [{"chain", "resi"}]
        self._repair_revisions = {}
        self._undo_structures: list[Path] = []
        self._redo_structures: list[Path] = []
        runner.job_finished.connect(self._job_finished)
        runner.job_failed.connect(self._job_failed)
        runner.job_cancelled.connect(self._job_cancelled)
        from mds.gui.health_session import ProteinHealthSession
        self.protein_health = ProteinHealthSession(runner, lambda: self.source_pdb, self,
            sequence_references=lambda: sorted(p for p in (self.project.root/"originals").iterdir()
                if p.suffix.lower() in (".pdb",".ent",".cif",".mmcif")) if self.project else ())
        self.structure_loaded.connect(self.protein_health.invalidate)
        self.structure_edited.connect(self.protein_health.invalidate)
        self.project_changed.connect(self.protein_health.invalidate)

    def check_chemistry(self):
        if self.chemistry is not None or self._chemistry_job is not None: return
        from mds.core.capabilities import ProbeChemistryJob
        self._chemistry_job=self._submit(ProbeChemistryJob(),self._chemistry_checked)

    def _chemistry_checked(self,status):
        self._chemistry_job=None
        self.chemistry=status
        self.chemistry_changed.emit(status)
        if not status.available: log.warning('Ligand and docking tools unavailable: %s',status.reason)

    def _require_chemistry(self):
        if self.chemistry is None:
            # Public controller calls can precede the startup background check.
            from mds.core.capabilities import check_chemistry
            self._chemistry_checked(check_chemistry())
        if self.chemistry.available: return True
        self.error.emit('Ligand and docking tools unavailable',
            'The chemistry backend could not load. Protein viewing, editing and health tools remain available.\n\n'+self.chemistry.reason)
        return False

    # ------------------------------------------------------------------ jobs
    def _submit(self, job: Job, on_done: Callable[[object], None]) -> int:
        job_id = self.runner.submit(job)
        self._callbacks[job_id] = on_done
        return job_id

    def _job_finished(self, job_id: int, result: object) -> None:
        cb = self._callbacks.pop(job_id, None)
        if cb:
            try:
                cb(result)
            except Exception as exc:  # noqa: BLE001
                log.exception("Post-processing of job %d failed", job_id)
                self.error.emit("Error", f"{type(exc).__name__}: {exc}")

    def _finish_receptor_check(self, job_id: int) -> None:
        if job_id == self._receptor_check_job:
            self._receptor_check_job = None
            self.receptor_check_busy.emit(False)

    def _job_failed(self, job_id: int, tb: str) -> None:
        if job_id==self._chemistry_job:
            from mds.core.capabilities import ChemistryStatus
            self._callbacks.pop(job_id,None)
            self._chemistry_checked(ChemistryStatus(False,'Chemistry check failed: '+(tb.strip().splitlines()[-1] if tb.strip() else 'unknown error')))
            return
        self._finish_receptor_check(job_id)
        job_name = self.runner.name(job_id)
        last_lines = [line.strip() for line in tb.splitlines() if line.strip()]
        detail = "\n".join(last_lines[-4:]) if last_lines else "Unknown error"
        if job_id == self._receptor_prep_job:
            self._receptor_prep_job = None
            self.receptor_preparation_busy.emit(False)
            self.report.emit("Receptor preparation failed", detail)
            self.preparation_failed.emit("receptor", detail)
        if job_id == self._ligand_prep_job:
            self._ligand_prep_job = None
            self.report.emit("Ligand preparation failed", detail)
            self.preparation_failed.emit("ligands", detail)
        if job_id == self._redock_validation_job:
            self._redock_validation_job = None
            self.redock_validation_busy.emit(False)
            self.redock_validation_ready.emit(None)
            self.report.emit("Redocking validation failed", detail)
        if self._callbacks.pop(job_id, None) is None:
            return
        last = detail
        if job_id == self._docking_job:
            self._docking_job = None
        if job_id == self._consistency_job:
            self._consistency_job = None
            self.consistency_busy.emit(False)
        if job_id == self._occupancy_job:
            self._occupancy_job = None
            self.occupancy_busy.emit(False)
        if job_id == self._cavity_job:
            self._cavity_job = None
            self.cavity_busy.emit(False)
        if job_id == self._run_comparison_job:
            self._run_comparison_job = None
            self.run_comparison_busy.emit(False)
        if job_id == self._interaction_job:
            self._interaction_job = None
        self.error.emit(self.runner.name(job_id) + " failed", last)

    def _job_cancelled(self, job_id: int) -> None:
        if job_id==self._chemistry_job:
            from mds.core.capabilities import ChemistryStatus
            self._callbacks.pop(job_id,None)
            self._chemistry_checked(ChemistryStatus(False,'Chemistry check cancelled. Restart WaweDock to check again.'))
            return
        self._finish_receptor_check(job_id)
        self._callbacks.pop(job_id, None)
        if job_id == self._docking_job:
            self._docking_job = None
            self.message.emit("Docking cancelled")
        if job_id == self._receptor_prep_job:
            self._receptor_prep_job = None
            self.receptor_preparation_busy.emit(False)
            self.preparation_failed.emit("receptor", "Receptor preparation cancelled.")
        if job_id == self._interaction_job:
            self._interaction_job = None
        if job_id == self._consistency_job:
            self._consistency_job = None
            self.consistency_busy.emit(False)
        if job_id == self._run_comparison_job:
            self._run_comparison_job = None
            self.run_comparison_busy.emit(False)
        if job_id == self._occupancy_job:
            self._occupancy_job = None
            self.occupancy_busy.emit(False)
        if job_id == self._cavity_job:
            self._cavity_job = None
            self.cavity_busy.emit(False)

    # --------------------------------------------------------------- project
    def ensure_project(self) -> Project:
        if self.project is None:
            docs = QStandardPaths.writableLocation(QStandardPaths.StandardLocation.DocumentsLocation)
            from datetime import datetime
            root = Path(docs) / "WaweDock Projects" / f"Project-{datetime.now():%Y%m%d-%H%M%S}"
            self.set_project(Project.create(root))
        return self.project  # type: ignore[return-value]

    def set_project(self, project: Project) -> None:
        self.project = project
        self.project_changed.emit()

    def new_project(self, root: Path) -> None:
        self.reset_state()
        self.set_project(Project.create(root))

    def reset_state(self) -> None:
        self._repair_revisions.clear()
        self.protein_health.invalidate()
        self._contact_queue.clear()
        self._box_geometry.clear()
        self._box_ligand_path = None
        self.source_pdb, self.receptor, self.box = None, None, None
        self.hetero, self.entries, self.prepared, self.outcomes = [], [], [], []
        self.reference, self.reference_name, self.run_dir = None, "", None
        self._cached_protein_rdkit = None
        self._reset_edit_history()

    def _reset_edit_history(self) -> None:
        self._undo_structures.clear()
        self._redo_structures.clear()
        self.clear_selection()
        self.edit_history_changed.emit(False, False)

    # ------------------------------------------------------------- structure
    def load_structure(self, path: Path) -> None:
        project = self.ensure_project()
        path = Path(path)
        try:
            st = read_structure(path)
        except PreparationError as exc:
            self.error.emit("Cannot open structure", str(exc))
            return
        copy = project.import_original(path)
        self._contact_queue.clear()
        self._box_geometry.clear()
        self._box_ligand_path = None
        self.source_pdb = copy
        self.receptor = None
        self._cached_protein_rdkit = None
        self._reset_edit_history()
        self.hetero = classify_hetero(st)
        self.hetero_found.emit(self.hetero)
        self.structure_loaded.emit(path.stem, str(copy))
        self.message.emit(f"Loaded {path.name}")

    def fetch_pdb(self, pdb_id: str) -> int:
        """Download an entry and load it, converting it from mmCIF first if it has to be.

        Returns the job id, so a window can follow this one job rather than every job.
        """
        project = self.ensure_project()
        job_id = self._submit(FetchPdbJob(pdb_id, project.root / "originals"), self._fetched)
        self.fetch_started.emit(job_id, pdb_id.strip().upper())
        return job_id

    def _fetched(self, result) -> None:
        """Load what the fetch produced, and say so when it is not what was asked for.

        The note is raised before the structure loads, not after: by then the viewer has the
        structure in it and a message about chain names reads as being about something else.
        """
        if getattr(result, "note", ""):
            self.fetch_note.emit(result.path.stem.upper(), result.note)
        elif getattr(result, "converted", False):
            self.message.emit(f"{result.path.stem.upper()} was released as mmCIF only and has "
                              f"been converted to PDB format.")
        self.load_structure(result.path)

    # -------------------------------------------------------------- receptor
    def inspect_receptor(self, options: ReceptorOptions) -> None:
        if self.source_pdb is None:
            self.error.emit("No structure", "Open a protein structure first.")
            return
        if self._receptor_check_job is not None:
            return
        source, project = self.source_pdb, self.project
        def done(result):
            self._receptor_check_job = None
            self.receptor_check_busy.emit(False)
            if self.source_pdb != source or self.project is not project:
                return
            self.report.emit("Receptor check", result.render())
            self.receptor_checked.emit(result)
        self._receptor_check_job = self._submit(InspectReceptorJob(source, options), done)
        self.receptor_check_busy.emit(True)

    def prepare_receptor(self, options: ReceptorOptions) -> None:
        if not self._require_chemistry(): return
        if self.source_pdb is None:
            self.error.emit("No structure", "Open a PDB/mmCIF structure first (File > Open Structure).")
            return
        if self._receptor_prep_job is not None:
            self.message.emit("Receptor preparation is already running.")
            return
        project = self.ensure_project()
        out = project.prepared_dir("receptor")
        source = self.source_pdb
        def done(result):
            self._receptor_prep_job = None
            self.receptor_preparation_busy.emit(False)
            if self.source_pdb == source:
                self._receptor_done(result)
        self._receptor_prep_job = self._submit(PrepareReceptorJob(source, out, options), done)
        self.receptor_preparation_busy.emit(True)

    def _receptor_done(self, result: ReceptorResult) -> None:
        self._receptor_prep_job = None
        self.receptor_preparation_busy.emit(False)
        self._contact_queue.clear()
        self._cached_protein_rdkit = None
        self.receptor = result
        self.hetero = result.hetero or self.hetero
        self.report.emit("Receptor preparation", result.report.render())
        self.receptor_prepared.emit(result)
        self.hetero_found.emit(self.hetero)
        self.save_project()
        n_warn = len(result.report.warnings)
        self.message.emit(f"Receptor prepared ({result.n_atoms} atoms, {n_warn} warning(s))")

    # --------------------------------------------------------------- ligands
    def add_smiles(self, smiles: str, name: str) -> bool:
        if not self._require_chemistry(): return False
        entry = entry_from_smiles(smiles, name or f"ligand_{len(self.entries) + 1}")
        if entry.mol is None:
            self.error.emit("Invalid structure", entry.error)
            return False
        self._add_entries([entry])
        return True

    def import_ligand_file(self, path: Path) -> None:
        if not self._require_chemistry(): return
        project = self.ensure_project()
        try:
            entries = read_ligands(Path(path))
        except PreparationError as exc:
            self.error.emit("Cannot read ligands", str(exc))
            return
        project.import_original(Path(path))
        bad = [e for e in entries if e.mol is None]
        if bad:
            self.report.emit("Ligand import", "\n".join(f"[ERROR  ] {e.name}: {e.error}" for e in bad))
        self._add_entries([e for e in entries if e.mol is not None])
        self.message.emit(f"Imported {len(entries) - len(bad)} ligand(s), {len(bad)} rejected")

    def _add_entries(self, entries: list[LigandEntry]) -> None:
        names = {e.name for e in self.entries}
        for e in entries:
            base, n = e.name, 2
            while e.name in names:
                e.name, n = f"{base}_{n}", n + 1
            names.add(e.name)
            self.entries.append(e)
        self.prepared = []
        self.ligands_changed.emit()

    def remove_ligand(self, name: str) -> None:
        self.entries = [e for e in self.entries if e.name != name]
        self.prepared = [p for p in self.prepared if p.name != name]
        self.ligands_changed.emit()

    def prepare_ligands(self, *, ionize: str, n_conformers: int, seed: int) -> None:
        if not self._require_chemistry(): return
        if not self.entries:
            self.error.emit("No ligands", "Add a SMILES string or import a ligand file first.")
            return
        self.ligand_options = {"ionize": ionize, "n_conformers": n_conformers, "seed": seed}
        out = self.ensure_project().prepared_dir("ligands")
        self._ligand_prep_job = self._submit(
            PrepareLigandsJob(list(self.entries), out, seed=seed, n_conformers=n_conformers,
                              ionize=ionize), self._ligands_done)

    def _ligands_done(self, outcome: LigandPrepOutcome) -> None:
        self._ligand_prep_job = None
        self.prepared = outcome.prepared
        lines = []
        for lig in outcome.prepared:
            lines.append(f"=== {lig.name} ({lig.smiles}) ===\n{lig.report.render()}")
        for name, rep in outcome.failures:
            lines.append(f"=== {name} - FAILED ===\n{rep.render()}")
        self.report.emit("Ligand preparation", "\n\n".join(lines))
        self.ligands_prepared.emit(outcome)
        self.save_project()
        self.message.emit(f"{len(outcome.prepared)} ligand(s) prepared, {len(outcome.failures)} failed")

    # ---------------------------------------------------------------- box
    def set_box(self, box: DockingBox | None) -> None:
        self.box = box
        self.box_changed.emit(box)

    def box_from_hetero(self, hetero: HeteroResidue, padding: float) -> DockingBox:
        assert hetero.extracted_to is not None
        self._box_ligand_path = hetero.extracted_to
        box = boxlib.box_from_ligand_file(hetero.extracted_to, padding)
        self.set_box(box)
        return box

    def box_from_residues(self, residues: set[tuple[str, int]], padding: float) -> DockingBox:
        if self.receptor is None:
            raise ValueError("Prepare the receptor first.")
        box = boxlib.box_from_residues(self.receptor.prepared_pdb, residues, padding)
        self.set_box(box)
        return box

    def blind_box(self) -> DockingBox:
        if self.receptor is None:
            raise ValueError("Prepare the receptor first.")
        box = boxlib.blind_box(self.receptor.prepared_pdb)
        self.set_box(box)
        return box

    def set_box_reference(self, path: Path | None) -> None:
        self._box_ligand_path = path
        if self.box is not None:
            self.box_changed.emit(self.box)

    def validate_box(self) -> Report:
        if self.box is None:
            rep = Report()
            rep.error("No docking box defined.")
            return rep
        extent = None
        if self.prepared:
            import numpy as np
            extent = max(self._box_geometry.extent(
                np.asarray(p.mol.GetConformer().GetPositions())[
                    [a.GetAtomicNum() != 1 for a in p.mol.GetAtoms()]]) for p in self.prepared)
        pdbqt = self.receptor.pdbqt if self.receptor else None
        receptor_xyz = self._box_geometry.file_coords(pdbqt) if pdbqt else None
        coords, label = None, "Reference ligand"
        try:
            if self._box_ligand_path is not None:
                coords = self._box_geometry.file_coords(self._box_ligand_path, ligand=True)
                label = f"Co-crystal ligand {self._box_ligand_path.stem}"
            elif self.reference is not None and self.reference.GetNumConformers():
                from rdkit import Chem
                coords = Chem.RemoveHs(self.reference).GetConformer().GetPositions()
                label = self.reference_name or label
        except (OSError, ValueError, RuntimeError) as exc:
            result = boxlib.validate_box(self.box, ligand_extent=extent, receptor_xyz=receptor_xyz)
            result.warn(f"Cannot check reference ligand fit: {exc}")
            return result
        return boxlib.validate_box(self.box, ligand_extent=extent, ligand_coords=coords,
                                   ligand_label=label, receptor_xyz=receptor_xyz)

    # ---------------------------------------------------------- reference
    def set_reference(self, hetero: HeteroResidue | None) -> None:
        if hetero is None or hetero.extracted_to is None:
            self.reference, self.reference_name = None, ""
            self.reference_changed.emit("")
            return
        if not self._require_chemistry(): return
        cache = self.ensure_project().prepared_dir("cache")
        self._submit(_ReferenceJob(hetero, cache), lambda r, h=hetero: self._reference_done(h, r))

    def _reference_done(self, hetero: HeteroResidue, result: tuple[Chem.Mol, Chem.Mol]) -> None:
        template, ref = result
        self.reference, self.reference_name = ref, hetero.label
        self.reference_changed.emit(hetero.label)
        self.message.emit(f"Reference pose set from {hetero.label} (RMSD will be reported)")

    def redock_cocrystal(self, hetero: HeteroResidue) -> None:
        """Queue the co-crystal ligand (re-embedded from its chemistry) for a redocking test."""
        if not self._require_chemistry(): return
        from rdkit import Chem
        def done(result: tuple[Chem.Mol, Chem.Mol]) -> None:
            from rdkit import Chem
            template, ref = result
            self.reference, self.reference_name = ref, hetero.label
            entry = LigandEntry(f"{hetero.name}_redock", Chem.Mol(template), "", "RCSB definition")
            self._add_entries([entry])
            self.box_from_hetero(hetero, 8.0)
            self.reference_changed.emit(hetero.label)
            self.message.emit(f"{hetero.name} queued for redocking; box set around the crystal ligand")
        cache = self.ensure_project().prepared_dir("cache")
        self._submit(_ReferenceJob(hetero, cache), done)

    def validate_redocking(self, hetero: HeteroResidue, *, exhaustiveness: int = 16,
                           ionize: str = "simple", seed: int = 7) -> None:
        """Run an independent co-crystal pose-reproduction validation in the background."""
        if not self._require_chemistry():
            return
        if self.source_pdb is None:
            self.error.emit("No structure", "Open a PDB/mmCIF structure first.")
            return
        if self._redock_validation_job is not None:
            self.message.emit("Redocking validation is already running.")
            return
        project = self.ensure_project()
        source = self.source_pdb
        out = project.prepared_dir("redocking") / hetero.name.upper()

        def done(result):
            self._redock_validation_job = None
            if self.source_pdb != source or self.project is not project:
                return
            self.redock_validation_busy.emit(False)
            self.redock_validation_ready.emit(result)
            rmsd = result.get("top_pose_rmsd_A")
            verdict = "SUCCESS (<2 Å)" if result.get("success_top_pose") else "NOT reproduced (≥2 Å)"
            rmsd_text = f"{rmsd:.2f} Å" if isinstance(rmsd, (int, float)) else "not available"
            score = result.get("top_score_kcal_per_mol")
            score_text = f"{score:.2f} kcal/mol" if isinstance(score, (int, float)) else "not available"
            self.report.emit(
                "Redocking validation",
                f"{hetero.label}\nTop-pose RMSD: {rmsd_text}\n"
                f"Top-pose score: {score_text}\nResult: {verdict}\n"
                f"Validation JSON: {out / 'validation.json'}",
            )
            self.message.emit(f"Redocking validation: {verdict}; top-pose RMSD {rmsd_text}")

        self._redock_validation_job = self._submit(
            RedockValidationJob(source, out, hetero, exhaustiveness=exhaustiveness,
                                ionize=ionize, seed=seed),
            done,
        )
        self.redock_validation_busy.emit(True)

    # ------------------------------------------------------------- docking
    def run_docking(self, params: DockingParameters) -> None:
        if not self._require_chemistry(): return
        if self.docking_running:
            self.message.emit("Docking is already running.")
            return
        problems = []
        if self.receptor is None:
            problems.append("Prepare the receptor first.")
        if not self.prepared:
            problems.append("Prepare at least one ligand first.")
        if self.box is None:
            problems.append("Define a docking box.")
        if problems:
            self.error.emit("Cannot start docking", "\n".join(problems))
            return
        box_report = self.validate_box()
        if box_report.errors:
            self.error.emit("Invalid docking box", "\n".join(box_report.errors))
            return
        self.params = params
        project = self.ensure_project()
        self.run_dir = project.new_run_dir()
        job = DockingJob(self.receptor.pdbqt, list(self.prepared), self.box, params, self.run_dir,  # type: ignore[union-attr]
                         self.reference, self.source_pdb.name if self.source_pdb else "")
        self._docking_job = self._submit(job, self._docking_done)
        self.docking_started.emit()
        self.message.emit("Docking started")

    def cancel_docking(self) -> None:
        if self._docking_job is not None:
            self.runner.cancel(self._docking_job)

    def _docking_done(self, outcomes: list[LigandOutcome]) -> None:
        self._docking_job = None
        self.outcomes = outcomes
        project = self.ensure_project()
        if self.run_dir is not None:
            runs = project.state.setdefault("runs", [])
            rel = project.rel(self.run_dir)
            if rel not in runs:
                runs.append(rel)
        self.docking_finished.emit(outcomes)
        self.save_project()
        ok = sum(1 for o in outcomes if o.status == "ok")
        self.message.emit(f"Docking finished: {ok}/{len(outcomes)} ligand(s) succeeded")

    @property
    def docking_running(self) -> bool:
        return self._docking_job is not None

    # -------------------------------------------------------------- analysis
    def contacts_for(self, outcome: LigandOutcome, pose_index: int) -> list[Contact]:
        if not self._require_chemistry(): return []
        if self.receptor is None:
            return []
        atoms = cached_protein_atoms(self.receptor.prepared_pdb)
        return pose_contacts(outcome.mols[pose_index], atoms)

    def request_contacts(self, outcome: LigandOutcome, pose_index: int) -> None:
        if not self._require_chemistry(): return
        if self.receptor is None:
            self._contact_queue.clear()
            self.contacts_ready.emit(outcome, pose_index, [])
            return
        receptor, project = self.receptor, self.project
        source = receptor.prepared_pdb

        def current():
            return self.project is project and self.receptor is receptor

        def done(contacts):
            if current():
                self.contacts_ready.emit(outcome, pose_index, contacts)

        def failed(message):
            if current():
                lines = message.strip().splitlines()
                self.contacts_failed.emit(outcome, pose_index, lines[-1] if lines else "Unknown error")

        self._contact_queue.submit(ContactsJob(source, outcome.mols[pose_index]), done, failed)

    def clear_contact_requests(self) -> None:
        self._contact_queue.clear()

    def analyze_interactions(self, outcome: LigandOutcome, pose_index: int) -> None:
        """Classified interactions, and a 2D diagram where possible, for one pose.

        Runs in the background through the backend chosen in Analyse > Interaction Backend,
        or the best one installed: PLIP, then ProLIF, then the bundled distance-based
        classification. Each caches the expensive part of reading the receptor, so later
        poses of the same receptor analyse in well under a second: ProLIF its one-time RDKit
        rebuild (Open Babel bond perception), PLIP the rewritten complex, and the distance
        backend the parsed atoms. Only ProLIF produces the 2D diagram.
        """
        if not self._require_chemistry(): return
        if self.receptor is None:
            self.error.emit("No receptor", "Prepare the receptor first.")
            return
        if self._interaction_job is not None:
            return  # a previous request is still running; its result will arrive shortly
        cached = None
        if self._cached_protein_rdkit is not None and self._cached_protein_rdkit[0] == self.receptor.prepared_pdb:
            cached = self._cached_protein_rdkit[1]
        self.interactions_started.emit()
        job = InteractionJob(self.receptor.prepared_pdb, outcome.mols[pose_index], cached_protein=cached)
        self._interaction_job = self.runner.submit(job)
        self._callbacks[self._interaction_job] = lambda r, o=outcome, i=pose_index: self._interactions_done(o, i, r)

    def _interactions_done(self, outcome: LigandOutcome, pose_index: int, result: tuple) -> None:
        self._interaction_job = None
        protein, interaction_result = result
        self._cached_protein_rdkit = (self.receptor.prepared_pdb, protein)
        self.interactions_ready.emit(outcome, pose_index, interaction_result)

    def compute_similarity(self, cutoff: float, reference_smiles: str = "") -> None:
        """Tanimoto similarity + clustering of the prepared ligands, run in the background."""
        if not self._require_chemistry(): return
        from rdkit import Chem
        if len(self.prepared) < 2:
            self.error.emit("Not enough ligands", "Prepare at least two ligands first.")
            return
        reference = None
        reference_smiles = reference_smiles.strip()
        if reference_smiles:
            reference = Chem.MolFromSmiles(reference_smiles)
            if reference is None:
                self.error.emit("Invalid reference", f"Could not parse SMILES: {reference_smiles}")
                return
        mols = [p.mol for p in self.prepared]
        names = [p.name for p in self.prepared]
        job = SimilarityJob(mols, names, cutoff, reference, reference_smiles)
        self._submit(job, self.similarity_ready.emit)

    def match_pharmacophore(self, pharmacophore, poses: list[tuple[object, object]]) -> None:
        """Score poses against an interaction pharmacophore in the background."""
        if not self._require_chemistry():
            return
        if not pharmacophore.features:
            self.error.emit("Empty pharmacophore",
                            "This pose produced no pharmacophore features to match against.")
            return
        if not poses:
            self.error.emit("No poses", "There are no docked poses to score.")
            return
        from mds.jobs.science_jobs import PharmacophoreMatchJob
        self._submit(PharmacophoreMatchJob(pharmacophore, poses), self.pharmacophore_matched.emit)

    def analyze_pose_consistency(self, reference, reference_label: str,
                                 poses: list[tuple[object, str, object]], options) -> None:
        """Compare poses with one reference pose in the background.

        The reference may be the co-crystal ligand or any docked pose; the caller decides. The
        receptor's RDKit model is shared with the interaction analysis, so running both costs
        the Open Babel rebuild only once.
        """
        if not self._require_chemistry():
            return
        if reference is None:
            self.error.emit("No reference pose",
                            "Choose a reference: the co-crystal ligand, or a docked pose you trust.")
            return
        if not poses:
            self.error.emit("No poses", "There are no docked poses to compare.")
            return
        if self._consistency_job is not None:
            return          # a previous comparison is still running
        cached, receptor_pdb = None, None
        if self.receptor is not None:
            receptor_pdb = self.receptor.prepared_pdb
            if self._cached_protein_rdkit is not None and self._cached_protein_rdkit[0] == receptor_pdb:
                cached = self._cached_protein_rdkit[1]
        job = PoseConsistencyJob(reference, reference_label, poses, options,
                                 receptor_pdb=receptor_pdb, cached_protein=cached)
        self.consistency_busy.emit(True)
        self._consistency_job = self._submit(
            job, lambda result, label=reference_label: self._consistency_done(label, result))

    def _consistency_done(self, reference_label: str, result: tuple) -> None:
        self._consistency_job = None
        protein, results = result
        if protein is not None and self.receptor is not None:
            self._cached_protein_rdkit = (self.receptor.prepared_pdb, protein)
        # Results first, then idle: a listener that treats "no longer busy" as a failed run must
        # already have seen the results by the time it is told the job stopped.
        self.consistency_ready.emit(reference_label, results)
        self.consistency_busy.emit(False)

    def analyze_occupancy(self, source: Path, ligand_resname: str,
                          ligand_smiles: str = "") -> None:
        """Analyze interaction occupancy across PDB models or a folder of PDB frames."""
        if not self._require_chemistry():
            return
        source = Path(source)
        ligand_resname = ligand_resname.strip().upper()
        if not ligand_resname:
            self.error.emit("Ligand residue missing", "Enter the ligand residue name, for example LIG.")
            return
        if not source.exists():
            self.error.emit("Trajectory source missing", f"Could not find {source}")
            return
        if self._occupancy_job is not None:
            return
        self.occupancy_busy.emit(True)
        job = OccupancyJob(source, ligand_resname, ligand_smiles.strip())
        self._occupancy_job = self._submit(job, self._occupancy_done)

    def _occupancy_done(self, result: object) -> None:
        self._occupancy_job = None
        self.occupancy_ready.emit(result)
        self.occupancy_busy.emit(False)

    def analyze_cavity(self, source: Path, probe_radius: float = 1.4,
                       grid_spacing: float = 0.8,
                       center: tuple[float, float, float] | None = None,
                       size: tuple[float, float, float] | None = None) -> None:
        source = Path(source)
        if not source.is_file():
            self.error.emit("Structure missing", f"Could not find {source}")
            return
        if self._cavity_job is not None:
            return
        self.cavity_busy.emit(True)
        job = CavityJob(source, probe_radius=probe_radius, grid_spacing=grid_spacing,
                        center=center, size=size)
        self._cavity_job = self._submit(job, self._cavity_done)

    def _cavity_done(self, result: object) -> None:
        self._cavity_job = None
        self.cavity_ready.emit(result)
        self.cavity_busy.emit(False)

    def compare_docking_runs(self, baseline: Path, comparison: Path) -> None:
        if self.project is None:
            self.error.emit("No project", "Open a WaweDock project with at least two docking runs.")
            return
        if self._run_comparison_job is not None:
            self.error.emit("Comparison in progress", "Wait for the current docking-run comparison to finish.")
            return
        root = self.project.root.resolve()
        paths = [Path(baseline).resolve(), Path(comparison).resolve()]
        try:
            for path in paths:
                path.relative_to(root)
        except ValueError:
            self.error.emit("Invalid run selection",
                            "Only docking runs inside the active WaweDock project can be compared.")
            return
        if paths[0] == paths[1]:
            self.error.emit("Invalid run selection", "Choose two different docking runs.")
            return

        self.run_comparison_busy.emit(True)
        self._run_comparison_job = self._submit(
            CompareRunsJob(paths[0], paths[1]), self._run_comparison_done
        )

    def _run_comparison_done(self, result: object) -> None:
        self._run_comparison_job = None
        self.run_comparison_ready.emit(result)
        self.run_comparison_busy.emit(False)

    @property
    def run_comparison_running(self) -> bool:
        return self._run_comparison_job is not None

    # -------------------------------------------------------------- selection
    def set_selection(self, detail: dict, summary: str) -> None:
        """Called when the viewer emits a selection event."""
        self.selection = detail or {}
        self.selection_changed.emit(self.selection, summary)

    def clear_selection(self) -> None:
        self.selection = {}
        self.selection_changed.emit({}, "")
        self.selection_cleared.emit()

    def expand_selection_to_chain(self) -> None:
        """Hand control to the viewer: it knows which chains each selected residue is in."""
        self.selection_expand_requested.emit()

    def invert_selection(self) -> None:
        self.selection_invert_requested.emit()

    def _edit_source_pdb(self, residues: list[dict], *, keep: bool) -> None:
        """Write an immutable structural revision and activate it in the viewer."""
        from mds.chem.edit import edit_atoms
        from mds.core.paths import revision_path
        if self.project is None or self.source_pdb is None or not residues:
            return
        src = self.source_pdb
        edits_dir = self.project.prepared_dir("edited_structure")
        suffix = ".cif" if src.suffix.lower() in (".cif", ".mmcif") else ".pdb"
        dst = revision_path(edits_dir, src.stem, "edit", suffix)
        try:
            n = edit_atoms(src, dst, residues, keep=keep)
        except (ValueError, RuntimeError, OSError) as exc:
            self.error.emit("Cannot edit structure", str(exc))
            return
        if not n:
            self.message.emit("No atoms changed.")
            return
        self._undo_structures.append(src)
        self._redo_structures.clear()
        self._activate_structure(dst)
        self.message.emit(f"Removed {n} atom(s). Undo is available; prepare the receptor again before docking.")

    def _activate_structure(self, path: Path) -> None:
        import gemmi
        previous = self.source_pdb
        st = gemmi.read_structure(str(path))
        self.source_pdb = path
        self.receptor = None
        self._cached_protein_rdkit = None
        self.reference, self.reference_name = None, ""
        self.reference_changed.emit("")
        self.set_box(None)
        self.hetero = classify_hetero(st) if len(st) else []
        self.clear_selection()
        self.hetero_found.emit(self.hetero)
        self.structure_edited.emit(previous.stem if previous else "", str(path))
        self.edit_history_changed.emit(bool(self._undo_structures), bool(self._redo_structures))
        self.save_project()

    def accept_protein_repair(self, result) -> bool:
        from mds.chem.repair import fingerprint
        if self.source_pdb is None or self.project is None:
            return False
        try:
            if not result.can_accept or Path(result.plan.source)!=self.source_pdb:
                raise ValueError("Repair candidate is blocked or belongs to an older structure.")
            if fingerprint(self.source_pdb)!=result.plan.source_sha256 or fingerprint(result.candidate)!=result.candidate_sha256:
                raise ValueError("Source or candidate changed; generate a new repair preview.")
        except (OSError,ValueError) as exc:
            self.error.emit("Cannot accept protein repair",str(exc))
            return False
        self._undo_structures.append(self.source_pdb)
        self._redo_structures.clear()
        self._repair_revisions[Path(result.candidate)] = result
        self._activate_structure(Path(result.candidate))
        self.message.emit("Repair revision activated. Review reconstructed atoms and prepare the receptor again before docking. Undo is available.")
        return True

    def undo_structure_edit(self) -> None:
        if self._undo_structures and self.source_pdb:
            self._redo_structures.append(self.source_pdb)
            self._activate_structure(self._undo_structures.pop())

    def redo_structure_edit(self) -> None:
        if self._redo_structures and self.source_pdb:
            self._undo_structures.append(self.source_pdb)
            self._activate_structure(self._redo_structures.pop())

    def cleanup_structure(self, *, waters=False, hetero=False, ligands=False,
                          remove_chains=(), retain_selected=True) -> None:
        from mds.chem.edit import cleanup_selection
        if self.source_pdb is None:
            return
        retained = self.selection.get(self.source_pdb.stem, []) if retain_selected else []
        try:
            victims = cleanup_selection(self.source_pdb, waters=waters, hetero=hetero,
                                        ligands=ligands, remove_chains=remove_chains, retain=retained)
        except (ValueError, RuntimeError, OSError) as exc:
            self.error.emit("Cannot clean up structure", str(exc))
            return
        if victims:
            self._edit_source_pdb(victims, keep=False)
        else:
            self.message.emit("No components match the cleanup options.")

    def delete_selected_residues(self) -> None:
        source_name = self.source_pdb.stem if self.source_pdb else ""
        residues: list[dict] = []
        for name, res_list in self.selection.items():
            if name == source_name:
                residues.extend(res_list)
        if not residues:
            self.error.emit("Delete selection", "Select residues on the loaded protein first.")
            return
        self._edit_source_pdb(residues, keep=False)

    def keep_only_selected_residues(self) -> None:
        source_name = self.source_pdb.stem if self.source_pdb else ""
        residues: list[dict] = []
        for name, res_list in self.selection.items():
            if name == source_name:
                residues.extend(res_list)
        if not residues:
            self.error.emit("Keep only selection", "Select residues on the loaded protein first.")
            return
        self._edit_source_pdb(residues, keep=True)

    # --------------------------------------------------------------- export
    def export_csv(self, path: Path) -> None:
        write_csv(path, results_rows(self.outcomes))

    def export_excel(self, path: Path) -> None:
        import pandas as pd
        rows = results_rows(self.outcomes)
        note = pd.DataFrame({"Note": [
            "Scores are predicted by AutoDock Vina's empirical scoring function (kcal/mol).",
            "They are not measured binding affinities and are not evidence of biological activity."]})
        with pd.ExcelWriter(path) as xl:
            pd.DataFrame(rows).to_excel(xl, sheet_name="Docking results", index=False)
            note.to_excel(xl, sheet_name="Read me", index=False)

    def export_sdf(self, path: Path) -> None:
        if not self._require_chemistry(): return
        from mds.chem.poses import write_poses_sdf
        mols, props = [], []
        for o in self.outcomes:
            for i, (p, m) in enumerate(zip(o.poses, o.mols)):
                r = o.reference_rmsd[i] if i < len(o.reference_rmsd) else None
                mols.append(m)
                props.append({"Name": o.name, "Rank": p.rank, "Score_kcal_per_mol": p.score,
                              "RMSD_to_reference": r if r is not None else ""})
        write_poses_sdf(Path(path), mols, props)

    # ----------------------------------------------------- project persistence
    def save_project(self) -> None:
        if self.project is None:
            return
        pr, st = self.project, self.project.state
        st["source_structure"] = pr.rel(self.source_pdb) if self.source_pdb else None
        st["receptor"] = ({"pdbqt": pr.rel(self.receptor.pdbqt),
                           "prepared_pdb": pr.rel(self.receptor.prepared_pdb),
                           "n_atoms": self.receptor.n_atoms} if self.receptor else None)
        # Unavailable chemistry must not overwrite ligand state we could not load.
        if self.entries and self.chemistry is not None and self.chemistry.available:
            from rdkit import Chem
            st["ligands"] = [{"name": e.name, "smiles": Chem.MolToSmiles(Chem.RemoveHs(e.mol))}
                             for e in self.entries if e.mol is not None]
        elif self.chemistry is not None and self.chemistry.available:
            st["ligands"] = []
        st["ligand_options"] = self.ligand_options
        st["box"] = self.box.as_dict() if self.box else None
        st["parameters"] = vars(self.params)
        backup = pr.save(keep_previous=self.project_shared)
        if backup is not None:
            self.message.emit(f"{pr.name} is open in more than one window; "
                              f"the previous project file was kept as {backup.name}.")

    def load_project_state(self) -> None:
        """Rebuild the workflow from ``project.json`` (called after opening a project)."""
        if self.project is None:
            return
        pr, st = self.project, self.project.state
        self.reset_state()
        if st.get("source_structure"):
            src = pr.abs(st["source_structure"])
            if src.exists():
                import gemmi
                self.source_pdb = src
                structure = gemmi.read_structure(str(src))
                self.hetero = classify_hetero(structure) if len(structure) else []
                self.structure_loaded.emit(src.stem, str(src))
        rec = st.get("receptor")
        if rec and pr.abs(rec["pdbqt"]).exists():
            lig_dir = pr.abs("prepared/receptor/extracted_ligands")
            hetero = list(self.hetero)
            for h in hetero:
                f = lig_dir / f"{h.name}_{h.chain}{h.number}.pdb"
                if h.kind == "ligand" and f.exists():
                    h.extracted_to = f
            self.receptor = ReceptorResult(pr.abs(rec["pdbqt"]), pr.abs(rec["prepared_pdb"]), Report(),
                                           hetero, rec.get("n_atoms", 0))
            self.receptor_prepared.emit(self.receptor)
        self.hetero_found.emit(self.hetero)
        if self.chemistry is None:
            from mds.core.capabilities import check_chemistry
            self._chemistry_checked(check_chemistry())
        if self.chemistry.available:
            for item in st.get("ligands", []):
                e = entry_from_smiles(item["smiles"], item["name"])
                if e.mol is not None:
                    self.entries.append(e)
        self.ligands_changed.emit()
        if st.get("box"):
            b = st["box"]
            self.set_box(DockingBox((b["center_x"], b["center_y"], b["center_z"]),
                                    (b["size_x"], b["size_y"], b["size_z"])))
        if st.get("parameters"):
            self.params = DockingParameters(**st["parameters"])
        self.ligand_options = st.get("ligand_options", self.ligand_options)
        runs = st.get("runs", [])
        if runs and self.chemistry.available:
            self._load_run(pr.abs(runs[-1]))
        self.project_changed.emit()

    def _load_run(self, run_dir: Path) -> None:
        import csv
        csv_path = run_dir / "results.csv"
        if not csv_path.exists():
            return
        self.run_dir = run_dir
        outcomes: dict[str, LigandOutcome] = {}
        with csv_path.open(newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        from mds.chem.workflow import _safe
        from mds.engines.base import Pose
        for row in rows:
            o = outcomes.setdefault(row["Ligand"], LigandOutcome(row["Ligand"], row.get("Status", "ok"),
                                                                 row.get("Message", ""),
                                                                 row.get("SMILES", ""),
                                                                 folder=run_dir / _safe(row["Ligand"])))
            if row.get("Status") == "ok" and row.get("Pose"):
                o.poses.append(Pose(int(row["Pose"]), float(row["Score (kcal/mol)"]),
                                    float(row.get("RMSD lb") or 0), float(row.get("RMSD ub") or 0), "",
                                    int(row.get("Conformer", 1)) - 1))
                r = row.get("RMSD to reference (A)")
                o.reference_rmsd.append(float(r) if r else None)
        for o in outcomes.values():
            sdf = (o.folder or run_dir) / "poses.sdf"
            if sdf.exists():
                from rdkit import Chem
                o.mols = [m for m in Chem.SDMolSupplier(str(sdf), removeHs=False) if m is not None]
        self.outcomes = [o for o in outcomes.values() if o.status != "ok" or len(o.mols) == len(o.poses)]
        self.docking_finished.emit(self.outcomes)
