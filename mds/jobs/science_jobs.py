"""Background jobs wrapping the scientific core (no widgets here)."""

from __future__ import annotations

import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path



from mds.chem.ligand import LigandEntry, PreparedLigand, prepare_ligand
from mds.chem.interactions import (BACKEND_NAMES, InteractionResult, classify, prolif_available,
                                  resolve_backend)
from mds.chem.receptor import (HeteroResidue, ReceptorOptions, ReceptorResult, inspect_receptor,
                               prepare_receptor)
from mds.chem.report import PreparationError, Report
from mds.chem.similarity import SimilarityResult, cluster, compare_to_reference
from mds.chem.workflow import DockingParameters, LigandOutcome, run_docking
from mds.chem.box import DockingBox
from mds.engines import VinaEngine
from mds.engines.base import DockingCancelled
from mds.jobs.runner import UNKNOWN_PROGRESS, Job, JobCancelled, JobContext


@dataclass(frozen=True)
class FetchedStructure:
    """What a fetch produced, and what the user has to be told about it."""

    path: Path
    #: What the file on disk is: "pdb" for a legacy PDB file, whether downloaded or
    #: written here, and "mmcif" when the entry could not be expressed as one.
    fmt: str
    #: Whether this PDB file was written from an mmCIF download rather than downloaded.
    converted: bool = False
    #: A plain sentence for the user when something about the file is not what they
    #: asked for: chains renamed, or no PDB file at all. Empty when nothing happened.
    note: str = ""


class FetchPdbJob(Job):
    """Download a structure from the RCSB Protein Data Bank.

    Entries too large or too complex for the fixed-width PDB format are released as mmCIF
    only, and ``files.rcsb.org`` answers 404 for their ``.pdb``. Rather than failing, this
    takes the mmCIF and converts it, which is what the user wanted in the first place. The
    conversion itself can fail where the format genuinely cannot hold the entry, and then
    the mmCIF is kept and loaded as it is: every reader in this application accepts one.
    """

    def __init__(self, pdb_id: str, dest_dir: Path) -> None:
        self.pdb_id = pdb_id.strip().upper()
        self.dest_dir = Path(dest_dir)
        self.name = f"Fetch {self.pdb_id} from RCSB PDB"

    def run(self, ctx: JobContext) -> FetchedStructure:
        if not (len(self.pdb_id) == 4 and self.pdb_id.isalnum()):
            raise ValueError(f"'{self.pdb_id}' is not a valid 4-character PDB ID")
        self.dest_dir.mkdir(parents=True, exist_ok=True)

        ctx.progress(4, f"Looking for a legacy PDB file for {self.pdb_id}")
        legacy = self._download("pdb", ctx, 5, 95)
        if legacy is not None:
            path = self.dest_dir / f"{self.pdb_id}.pdb"
            path.write_bytes(legacy)
            ctx.progress(100, "Downloaded")
            return FetchedStructure(path, "pdb")

        ctx.progress(6, f"The PDB has no legacy PDB file for {self.pdb_id}. Downloading mmCIF.")
        data = self._download("cif", ctx, 8, 70)
        if data is None:
            raise RuntimeError(
                f"The PDB has neither a PDB nor an mmCIF file for {self.pdb_id}. "
                "Check the ID; obsolete entries are not served.")
        cif = self.dest_dir / f"{self.pdb_id}.cif"
        cif.write_bytes(data)

        ctx.check_cancelled()
        ctx.progress(74, "Converting the mmCIF file to PDB format")
        path = self.dest_dir / f"{self.pdb_id}.pdb"
        note = _convert_to_pdb(cif, path)
        if note is None:
            ctx.progress(100, "Loading the mmCIF file")
            return FetchedStructure(
                cif, "mmcif", note=(
                    f"{self.pdb_id} is larger than the PDB format can hold, so it could not be "
                    "converted. The mmCIF file has been loaded instead, which this application "
                    "reads everywhere a PDB file is read."))
        ctx.progress(100, "Converted to PDB")
        return FetchedStructure(path, "pdb", converted=True, note=note)

    def _download(self, extension: str, ctx: JobContext, start: float, end: float) -> bytes | None:
        """The file's bytes, or ``None`` when the PDB does not have that format for this entry.

        Read in chunks so that a 200 MB mmCIF reports progress and can be cancelled, rather
        than freezing on one read for minutes with nothing on screen.
        """
        url = f"https://files.rcsb.org/download/{self.pdb_id}.{extension}"
        try:
            with urllib.request.urlopen(url, timeout=60) as response:  # noqa: S310 - fixed host
                total = int(response.headers.get("Content-Length") or 0)
                chunks, seen = [], 0
                while True:
                    ctx.check_cancelled()
                    chunk = response.read(1 << 18)
                    if not chunk:
                        break
                    chunks.append(chunk)
                    seen += len(chunk)
                    if total:
                        ctx.progress(start + (end - start) * seen / total,
                                     f"Downloading {self.pdb_id}.{extension} "
                                     f"({seen / 1e6:.1f} of {total / 1e6:.1f} MB)")
                    else:
                        # files.rcsb.org sends every file chunked, with no Content-Length,
                        # so this is the path that actually runs. A bar parked at one number
                        # for a 200 MB download reads as a stuck job; an indeterminate one
                        # does not, and the megabyte count carries the real news.
                        ctx.progress(UNKNOWN_PROGRESS,
                                     f"Downloading {self.pdb_id}.{extension} "
                                     f"({seen / 1e6:.1f} MB)")
                return b"".join(chunks)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return None
            raise RuntimeError(f"Download failed for {self.pdb_id}: {exc}") from exc
        except JobCancelled:
            raise
        except Exception as exc:  # noqa: BLE001
            raise RuntimeError(f"Download failed for {self.pdb_id}: {exc}") from exc


def _convert_to_pdb(cif: Path, out: Path) -> str | None:
    """Write ``cif`` out as a PDB file, or return ``None`` if the format cannot hold it.

    The PDB format has one character for a chain name and five digits for an atom serial,
    and an entry released as mmCIF only is usually one that breaks one of those. Long chain
    names can be worked around by renaming them, which is worth doing because the structure
    is otherwise intact, but the user has to be told: the names they will see in residue
    labels are then not the names in the paper. Nothing else is worked around.
    """
    import gemmi

    structure = gemmi.read_structure(str(cif))
    structure.setup_entities()
    try:
        structure.write_pdb(str(out))
        return ""
    except Exception:  # noqa: BLE001 - gemmi raises RuntimeError with the reason in its text
        out.unlink(missing_ok=True)
    try:
        structure.shorten_chain_names()
        structure.write_pdb(str(out))
    except Exception:  # noqa: BLE001 - the entry genuinely does not fit the format
        out.unlink(missing_ok=True)
        return None
    return ("Chain names in this entry are longer than the PDB format allows, so they were "
            "renamed during conversion. Residue labels here will not match the chain names "
            "in the PDB entry or in a paper quoting it.")


class ContactsJob(Job):
    def __init__(self, source: Path, pose) -> None:
        self.source, self.pose = Path(source), pose
        self.name = "Pose contact preview"

    def run(self, ctx: JobContext):
        from mds.chem.contacts import cached_protein_atoms, pose_contacts
        ctx.check_cancelled()
        protein = cached_protein_atoms(self.source)
        ctx.check_cancelled()
        result = pose_contacts(self.pose, protein)
        ctx.check_cancelled()
        return result


class InspectReceptorJob(Job):
    def __init__(self, source: Path, options: ReceptorOptions) -> None:
        self.source, self.options = Path(source), options
        self.name = f"Check receptor {self.source.name}"

    def run(self, ctx: JobContext) -> Report:
        ctx.check_cancelled()
        ctx.progress(10, "Checking receptor structure and preparation options")
        result = inspect_receptor(self.source, self.options)
        ctx.check_cancelled()
        ctx.progress(100, "Receptor check complete")
        return result


class PrepareReceptorJob(Job):
    def __init__(self, source: Path, out_dir: Path, options: ReceptorOptions) -> None:
        self.source, self.out_dir, self.options = Path(source), Path(out_dir), options
        self.name = f"Prepare receptor {self.source.name}"

    def run(self, ctx: JobContext) -> ReceptorResult:
        ctx.progress(5, "Cleaning structure and adding hydrogens")
        result = prepare_receptor(self.source, self.out_dir, self.options)
        ctx.progress(100, "Receptor ready")
        return result


class RedockValidationJob(Job):
    """Run the independent redocking validation pipeline in a background job."""

    def __init__(self, source: Path, out_dir: Path, hetero: HeteroResidue, *,
                 exhaustiveness: int = 16, ionize: str = "simple", seed: int = 7) -> None:
        self.source, self.out_dir = Path(source), Path(out_dir)
        self.hetero = hetero
        self.exhaustiveness = exhaustiveness
        self.ionize = ionize
        self.seed = seed
        self.name = f"Validate redocking {hetero.name}"

    def run(self, ctx: JobContext) -> dict:
        from rdkit import Chem
        from mds.chem.poses import fetch_ccd_template
        from mds.validation import redock

        ctx.check_cancelled()
        ctx.progress(5, "Fetching the co-crystal ligand definition")
        cache = self.out_dir / "cache"
        template = fetch_ccd_template(self.hetero.name, cache)
        if template is None:
            raise RuntimeError(f"No crystal ligand definition is available for {self.hetero.name}")
        smiles = Chem.MolToSmiles(Chem.RemoveHs(template), isomericSmiles=True)
        ctx.check_cancelled()
        ctx.progress(15, "Preparing receptor and running validation docking")
        result = redock(
            self.source,
            self.hetero.name,
            smiles,
            self.out_dir,
            exhaustiveness=self.exhaustiveness,
            ionize=self.ionize,
            seed=self.seed,
        )
        ctx.check_cancelled()
        ctx.progress(100, "Redocking validation complete")
        return result


@dataclass
class LigandPrepOutcome:
    prepared: list[PreparedLigand]
    failures: list[tuple[str, Report]]


class PrepareLigandsJob(Job):
    def __init__(self, entries: list[LigandEntry], out_dir: Path, *, seed: int, n_conformers: int,
                 ionize: str) -> None:
        self.entries, self.out_dir = entries, Path(out_dir)
        self.seed, self.n_conformers, self.ionize = seed, n_conformers, ionize
        self.name = f"Prepare {len(entries)} ligand(s)"

    def run(self, ctx: JobContext) -> LigandPrepOutcome:
        prepared: list[PreparedLigand] = []
        failures: list[tuple[str, Report]] = []
        for i, entry in enumerate(self.entries, start=1):
            ctx.check_cancelled()
            ctx.progress(100 * (i - 1) / len(self.entries), f"{entry.name} ({i}/{len(self.entries)})")
            try:
                lig = prepare_ligand(entry, seed=self.seed, n_conformers=self.n_conformers,
                                     ionize=self.ionize)
                lig.write(self.out_dir)
                prepared.append(lig)
            except PreparationError as exc:
                failures.append((entry.name, exc.report if exc.report.entries else _single(str(exc))))
        ctx.progress(100, "Ligands prepared")
        return LigandPrepOutcome(prepared, failures)


def _single(message: str) -> Report:
    rep = Report()
    rep.error(message)
    return rep


class DockingJob(Job):
    def __init__(self, receptor_pdbqt: Path, ligands: list[PreparedLigand], box: DockingBox,
                 params: DockingParameters, run_dir: Path, reference: Chem.Mol | None,
                 receptor_name: str) -> None:
        self.args = (receptor_pdbqt, ligands, box, params, run_dir)
        self.reference, self.receptor_name = reference, receptor_name
        self.name = f"AutoDock Vina: {len(ligands)} ligand(s)"

    def run(self, ctx: JobContext) -> list[LigandOutcome]:
        receptor_pdbqt, ligands, box, params, run_dir = self.args
        try:
            return run_docking(VinaEngine(), receptor_pdbqt, ligands, box, params, run_dir,
                               reference=self.reference, progress=ctx.progress,
                               cancelled=lambda: ctx.cancelled, receptor_name=self.receptor_name)
        except DockingCancelled:
            ctx.check_cancelled()
            raise


class OccupancyJob(Job):
    """Analyze protein-ligand interaction occupancy across PDB frames."""

    def __init__(self, source: Path, ligand_resname: str, ligand_smiles: str = "") -> None:
        self.source = Path(source)
        self.ligand_resname = ligand_resname
        self.ligand_smiles = ligand_smiles
        self.name = f"Interaction occupancy ({ligand_resname})"

    def run(self, ctx: JobContext):
        from mds.chem.occupancy import analyze_occupancy

        def progress(index: int, total: int, message: str) -> None:
            ctx.check_cancelled()
            ctx.progress(100 * index / max(1, total), message)

        result = analyze_occupancy(
            self.source,
            self.ligand_resname,
            self.ligand_smiles,
            progress=progress,
        )
        ctx.progress(100, "Interaction occupancy complete")
        return result


class InteractionJob(Job):
    """Classified interactions and a 2D diagram for one docked pose.

    Uses ProLIF, which tests distance and angle, where Open Babel is installed.
    The packaged application cannot bundle Open Babel, which is GPL-2.0, so
    there it falls back to the bundled distance-only classification rather than
    leaving the feature missing. Rebuilding the receptor as an RDKit molecule is
    the slow part of the ProLIF path (roughly a second for a few thousand
    atoms); the caller passes a cached result in when analysing several poses of
    the same receptor so it is only built once. The fallback needs no such
    model and hands back ``None`` in its place.
    """

    def __init__(self, receptor_pdb: Path, pose, *, cached_protein=None) -> None:
        self.receptor_pdb, self.pose, self.cached_protein = Path(receptor_pdb), pose, cached_protein
        self.backend = resolve_backend()
        self.name = f"Interaction analysis ({BACKEND_NAMES[self.backend]})"

    def run(self, ctx: JobContext) -> tuple[object, InteractionResult]:
        if self.backend == "prolif":
            ctx.progress(10, "Building protein model")
        ctx.progress(50, "Classifying contacts")
        protein, result = classify(self.receptor_pdb, self.pose,
                                   protein_rdkit=self.cached_protein, backend=self.backend)
        ctx.progress(100, "Interaction analysis complete")
        return protein, result


class PharmacophoreMatchJob(Job):
    """Score every supplied pose against one interaction pharmacophore.

    Pure RDKit: unlike :class:`InteractionJob` this needs no Open Babel protein model, so it
    runs wherever the chemistry backend loads at all.
    """

    def __init__(self, pharmacophore, poses: list[tuple[object, "Chem.Mol"]]) -> None:
        self.pharmacophore, self.poses = pharmacophore, poses
        self.name = f"Pharmacophore matching ({len(poses)} poses)"

    def run(self, ctx: JobContext) -> list[tuple[object, object]]:
        from mds.chem.pharmacophore import match

        out = []
        for index, (key, mol) in enumerate(self.poses):
            ctx.check_cancelled()
            ctx.progress(100 * index / max(1, len(self.poses)), f"Matching pose {index + 1}")
            out.append((key, match(self.pharmacophore, mol)))
        ctx.progress(100, "Pharmacophore matching complete")
        return out


class SimilarityJob(Job):
    """Tanimoto similarity + Butina clustering of the prepared ligands."""

    def __init__(self, mols: list[Chem.Mol], names: list[str], cutoff: float,
                 reference: Chem.Mol | None = None, reference_name: str = "") -> None:
        self.mols, self.names, self.cutoff = mols, names, cutoff
        self.reference, self.reference_name = reference, reference_name
        self.name = f"Similarity & clustering ({len(mols)} ligands)"

    def run(self, ctx: JobContext) -> SimilarityResult:
        ctx.progress(20, "Computing fingerprints")
        if self.reference is not None:
            result = compare_to_reference(self.mols, self.names, self.reference, self.reference_name,
                                          cutoff=self.cutoff)
        else:
            result = cluster(self.mols, self.names, cutoff=self.cutoff)
        ctx.progress(100, "Clustering complete")
        return result


class PoseConsistencyJob(Job):
    """Compare every supplied pose with one reference pose along the six consistency axes.

    The interaction axis needs the receptor rebuilt as an RDKit molecule (Open Babel bond
    perception) and one ProLIF run per pose, so the protein model is built once here and
    handed back for the caller to cache, exactly as :class:`InteractionJob` does. When that
    backend is missing the job still runs and reports the remaining axes, with the reason
    recorded against every pose rather than silently omitted.
    """

    def __init__(self, reference, reference_label: str,
                 poses: list[tuple[object, str, "Chem.Mol"]], options, *,
                 receptor_pdb: Path | None = None, cached_protein=None) -> None:
        self.reference, self.reference_label = reference, reference_label
        self.poses, self.options = poses, options
        self.receptor_pdb = Path(receptor_pdb) if receptor_pdb else None
        self.cached_protein = cached_protein
        self.name = f"Pose consistency ({len(poses)} poses vs {reference_label})"

    def run(self, ctx: JobContext) -> tuple[object, list[tuple[object, object]]]:
        from dataclasses import replace

        from mds.chem.pose_consistency import compare

        options, protein, reference_contacts = self.options, self.cached_protein, None
        disabled = ""
        classified = False
        # Pinned for the whole job: every pose must be measured against the reference by the
        # same rules, and a backend that changed halfway through would make the fingerprint
        # axis meaningless. PLIP reads the receptor file itself, so where there is no file but
        # a ProLIF model was cached, ProLIF is the only backend that can still run.
        backend = resolve_backend()
        if self.receptor_pdb is None and protein is not None and prolif_available():
            backend = "prolif"
        if options.interactions:
            try:
                if self.receptor_pdb is None and backend != "prolif":
                    raise PreparationError("No prepared receptor, so interactions could not "
                                           "be classified.")
                ctx.progress(12, f"Classifying interactions for {self.reference_label}")
                built, reference = classify(self.receptor_pdb, self.reference, diagram=False,
                                            protein_rdkit=protein, backend=backend)
                protein = built if built is not None else protein
                reference_contacts = reference.contacts
                classified = True
            except PreparationError as exc:
                # Reported against every pose instead of being dropped, so the table can never
                # look as though the interaction axis simply scored zero.
                disabled = f"Interaction axis unavailable: {exc}"
                options = replace(options, interactions=False)
                reference_contacts = None

        results: list[tuple[object, object]] = []
        for index, (key, label, mol) in enumerate(self.poses):
            ctx.check_cancelled()
            ctx.progress(15 + 85 * index / max(1, len(self.poses)),
                         f"{label} ({index + 1}/{len(self.poses)})")
            pose_contacts = None
            if options.interactions and classified:
                pose_contacts = classify(self.receptor_pdb, mol, diagram=False,
                                         protein_rdkit=protein, backend=backend)[1].contacts
            outcome = compare(self.reference, mol, label, options=options,
                              reference_contacts=reference_contacts,
                              pose_contacts=pose_contacts)
            if disabled:
                outcome = replace(outcome, notes=(disabled, *outcome.notes))
            results.append((key, outcome))
        ctx.progress(100, "Pose consistency complete")
        return protein, results


class CompareRunsJob(Job):
    def __init__(self, baseline: Path, comparison: Path) -> None:
        self.baseline = Path(baseline)
        self.comparison = Path(comparison)
        self.name = f"Compare docking runs: {self.baseline.name} vs {self.comparison.name}"

    def run(self, ctx: JobContext):
        from mds.chem.run_comparison import compare_runs

        return compare_runs(
            self.baseline,
            self.comparison,
            check_cancelled=ctx.check_cancelled,
            progress=ctx.progress,
        )
