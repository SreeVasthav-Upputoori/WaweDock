"""Geometry checks for a positioned reference, distinct from ligand size advisories."""
from pathlib import Path
import json
import numpy as np
import pytest
from conftest import wait_until
from mds.chem.box import DockingBox, box_from_coords, receptor_atom_coords, validate_box


def test_positioned_ligand_fit_reports_counts_and_clearance():
    box=DockingBox((10,20,30),(10,10,10))
    inside=np.array([[10,20,30],[11,21,31]])
    report=validate_box(box,ligand_coords=inside,ligand_label='BEN A:1')
    assert not report.errors and not report.warnings
    assert 'all 2 heavy atoms inside' in report.render()
    assert '4.00 A' in report.render()
    outside=np.array([[10,20,30],[16,20,30],[10,13,30]])
    report=validate_box(box,ligand_coords=outside)
    assert any('2/3 heavy atom(s) outside' in w and '2.00 A' in w for w in report.warnings)
    assert not report.errors  # This pose is advisory, not a restriction on docking search.


def test_box_face_and_near_face_are_not_misclassified_as_outside():
    box=DockingBox((0,0,0),(10,10,10))
    report=validate_box(box,ligand_coords=np.array([[5,0,0],[-5,0,0],[5+1e-8,0,0]]))
    assert 'all 3 heavy atoms inside' in report.render()
    assert any('less than 2 A' in w for w in report.warnings)
    assert not any('outside' in w for w in report.warnings)


@pytest.mark.parametrize('box',[DockingBox((float('nan'),0,0),(10,10,10)),
                                DockingBox((0,0,0),(float('inf'),10,10)),
                                DockingBox((0,0,0),(0,10,10))])
def test_invalid_box_rejected(box):
    assert validate_box(box).errors


def test_unpositioned_ligand_is_not_compared_with_box_origin():
    report=validate_box(DockingBox((100,100,100),(10,10,10)),ligand_extent=12)
    assert not report.errors
    assert 'No positioned reference ligand' in report.render()
    assert any('longest dimension' in w for w in report.warnings)
    assert not any('atom(s) outside' in w for w in report.warnings)


def test_empty_receptor_and_invalid_reference_have_useful_messages(tmp_path):
    path=tmp_path/'empty.pdbqt'; path.write_text('REMARK no atoms\n')
    assert receptor_atom_coords(path).shape==(0,3)
    report=validate_box(DockingBox((0,0,0),(10,10,10)),path,ligand_coords=np.array([[np.nan,0,0]]))
    assert any('no receptor atoms' in e for e in report.errors)
    assert any('cannot assess fit' in w for w in report.warnings)
    with pytest.raises(ValueError): box_from_coords(np.array([[np.nan,0,0]]))


def test_viewer_box_status_colors_preserve_camera(qapp):
    """The box is one translucent body plus twelve edge cylinders, all one colour.

    The edges are cylinders rather than a wireframe because WebGL ignores any line width
    above one pixel, which left the box a hairline that users could not pick out against
    a pocket. Drawing it must still never move the camera.
    """
    # The standalone viewer needs no RDKit, allowing real rendering validation.
    from mds.render.mol3d import Mol3DViewer
    viewer=Mol3DViewer()
    viewer.resize(500,400); viewer.show()
    try:
        assert wait_until(lambda:viewer._ready,20)
        # With no protein loaded on a dark page, an "ok" box is white; the two alert
        # colours never change, whatever is on screen.
        for status,color in [('ok','#ffffff'),('warning','#f39c12'),('error','#e74c3c')]:
            results=[]
            script="""JSON.stringify((() => {
              const before=viewer.getView();
              const addBox=viewer.addBox, addCyl=viewer.addCylinder;
              const boxes=[], cylinders=[];
              viewer.addBox=function(spec) { boxes.push(spec.color); return addBox.call(this,spec); };
              viewer.addCylinder=function(spec) { cylinders.push(spec); return addCyl.call(this,spec); };
              try { showBox([1,2,3],[10,12,14],STATUS); }
              finally { viewer.addBox=addBox; viewer.addCylinder=addCyl; }
              const ends = cylinders.map(c => [c.start.x,c.start.y,c.start.z,c.end.x,c.end.y,c.end.z].join(","));
              return {boxes, edges:cylinders.length, edgeColors:[...new Set(cylinders.map(c=>c.color))],
                      radii:[...new Set(cylinders.map(c=>c.radius))], distinctEdges:new Set(ends).size,
                      count:boxShapes.length,
                      same:JSON.stringify(before)===JSON.stringify(viewer.getView())};
            })())""".replace('STATUS',json.dumps(status))
            viewer.page().runJavaScript(script,results.append)
            assert wait_until(lambda:bool(results),10)
            result=json.loads(results[0])
            assert result['boxes']==[color], 'one translucent body'
            assert result['edges']==12, 'a cuboid has twelve edges'
            assert result['distinctEdges']==12, 'no edge drawn twice'
            assert result['edgeColors']==[color], 'the edges match the status colour'
            assert result['count']==13
            assert result['same'], 'drawing the box must not move the camera'
            assert result['radii'][0]>0.05, 'thick enough to see, not a hairline'
    finally:
        viewer.close()


def test_box_edges_thicken_with_the_box_but_stay_within_bounds(qapp):
    """A screening box the size of a protein and a pocket-sized one must both read."""
    from mds.render.mol3d import Mol3DViewer
    viewer=Mol3DViewer()
    viewer.resize(400,300); viewer.show()
    try:
        assert wait_until(lambda:viewer._ready,20)
        results=[]
        viewer.page().runJavaScript(
            "JSON.stringify([[6,6,6],[24,24,24],[90,90,90]].map(boxEdgeRadius))",
            results.append)
        assert wait_until(lambda:bool(results),10)
        small,medium,large=json.loads(results[0])
        assert small==pytest.approx(0.07), 'clamped so a small box is not swallowed'
        assert medium==pytest.approx(24/220), 'a pocket-sized box reads clearly'
        assert large==pytest.approx(0.15), 'clamped so a huge box is not a slab'
        assert small<medium<large
        assert large<0.19, 'above this the edges look heavy and crowd the pocket'
    finally:
        viewer.close()


def test_controller_tracks_positioned_reference_and_manual_box(qapp,tmp_path):
    from mds.gui.controller import Controller
    from mds.jobs import JobRunner
    import gemmi
    ligand=tmp_path/'BEN.pdb'
    residue=gemmi.Residue(); residue.name='BEN'; residue.seqid=gemmi.SeqId(1,' '); residue.het_flag='H'
    atom=gemmi.Atom(); atom.name='C1'; atom.element=gemmi.Element('C'); atom.pos=gemmi.Position(10,20,30)
    residue.add_atom(atom)
    structure=gemmi.Structure(); model=gemmi.Model('1'); chain=gemmi.Chain('A')
    chain.add_residue(residue); model.add_chain(chain); structure.add_model(model); structure.write_pdb(str(ligand))
    controller=Controller(JobRunner())
    controller.set_box_reference(ligand)
    controller.set_box(DockingBox((10,20,30),(10,10,10)))
    assert 'all 1 heavy atoms inside' in controller.validate_box().render()
    controller.set_box(DockingBox((100,20,30),(10,10,10)))
    assert any('1/1 heavy atom(s) outside' in w for w in controller.validate_box().warnings)
    controller.set_box_reference(None)
    assert 'No positioned reference ligand' in controller.validate_box().render()


# --------------------------------------------- the box colour follows the protein


def _probe(viewer,script):
    """Run one JavaScript expression in the viewer and return its parsed JSON result."""
    results=[]
    viewer.page().runJavaScript(script,results.append)
    assert wait_until(lambda:bool(results),10)
    return json.loads(results[0])


@pytest.fixture
def loaded_viewer(qapp,tmp_path):
    """A viewer holding one small protein, so colour schemes have something to act on."""
    from mds.render.mol3d import Mol3DViewer
    pdb="\n".join(
        f"ATOM  {i:5d}  CA  GLY A{i:4d}    {i*3.8:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C"
        for i in range(1,9))+"\nEND\n"
    viewer=Mol3DViewer()
    viewer.resize(420,340); viewer.show()
    assert wait_until(lambda:viewer._ready,20)
    viewer.add_object("p",pdb,"pdb","protein")
    assert wait_until(lambda:_probe(viewer,'JSON.stringify(Object.keys(objects).length)')==1,10)
    viewer.show_box((0,0,0),(10,10,10),"ok")
    try:
        yield viewer
    finally:
        viewer.close()


@pytest.mark.parametrize('scheme',['spectrum','chain','residue','secondary structure','element'])
def test_a_multicoloured_protein_gets_a_white_box(loaded_viewer,scheme):
    """No single hue reads across a rainbow or a chain map; white does."""
    loaded_viewer.set_color_scheme("p",scheme)
    assert _probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#ffffff'


def test_a_white_protein_gets_a_coloured_box(loaded_viewer):
    """White on white would vanish, which is the whole point of choosing by contrast."""
    loaded_viewer.page().runJavaScript("setCustomColor('p','#f2f2f2');")
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(proteinReadsWhite())') is True,10)
    assert _probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#2E86FF'


def test_a_dark_protein_keeps_the_white_box(loaded_viewer):
    loaded_viewer.page().runJavaScript("setCustomColor('p','#102030');")
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(proteinReadsWhite())') is False,10)
    assert _probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#ffffff'


def test_the_light_theme_never_draws_a_white_box(loaded_viewer):
    """A white box on the light theme's white page would be invisible."""
    loaded_viewer.set_background(False)
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#2E86FF',10)
    loaded_viewer.set_background(True)
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#ffffff',10)


def test_changing_the_colour_scheme_recolours_a_box_already_on_screen(loaded_viewer):
    """The box is redrawn underneath the user, not left in the old colour until next time."""
    loaded_viewer.page().runJavaScript("setCustomColor('p','#f2f2f2');")
    assert wait_until(
        lambda:_probe(loaded_viewer,'JSON.stringify(boxShapes.length>0 && boxState!==null)') is True,10)
    assert _probe(loaded_viewer,'JSON.stringify(boxState.status)')=='ok'
    loaded_viewer.set_color_scheme("p","spectrum")
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(boxBaseColor())')=='#ffffff',10)
    assert _probe(loaded_viewer,'JSON.stringify(boxShapes.length)')==13, 'still one body and twelve edges'


def test_clearing_the_box_forgets_it(loaded_viewer):
    loaded_viewer.clear_box()
    assert wait_until(lambda:_probe(loaded_viewer,'JSON.stringify(boxState===null)') is True,10)
    loaded_viewer.set_color_scheme("p","spectrum")   # must not resurrect it
    assert _probe(loaded_viewer,'JSON.stringify(boxShapes.length)')==0


def test_an_alert_box_keeps_its_colour_over_any_protein(loaded_viewer):
    """Contrast must never mute a warning: those colours say the box itself is wrong."""
    loaded_viewer.set_color_scheme("p","spectrum")
    for status,color in (("warning","#f39c12"),("error","#e74c3c")):
        loaded_viewer.show_box((0,0,0),(10,10,10),status)
        assert wait_until(
            lambda c=color:_probe(loaded_viewer,'JSON.stringify(boxShapes.length)')==13,10)
        got=_probe(loaded_viewer,
                   "JSON.stringify((() => { const seen=[]; const add=viewer.addCylinder;"
                   "viewer.addCylinder=function(s){seen.push(s.color);return add.call(this,s);};"
                   f"try {{ showBox([0,0,0],[10,10,10],{json.dumps(status)}); }}"
                   "finally { viewer.addCylinder=add; }"
                   "return [...new Set(seen)]; })())")
        assert got==[color]


def test_every_box_is_filled_with_the_same_see_through_sheet(loaded_viewer):
    """The faces have to be visible on a dark page, and the pocket visible through them."""
    loaded_viewer.set_color_scheme("p","spectrum")
    opacities=_probe(loaded_viewer,
        "JSON.stringify((() => { const seen=[]; const add=viewer.addBox;"
        "viewer.addBox=function(s){seen.push([s.color,s.opacity]);return add.call(this,s);};"
        "try { showBox([0,0,0],[10,10,10],'ok'); showBox([0,0,0],[10,10,10],'error'); }"
        "finally { viewer.addBox=add; } return seen; })())")
    colours={c for c,_ in opacities}
    assert colours=={'#ffffff','#e74c3c'}, 'one body per box, in the box\'s own colour'
    assert {o for _,o in opacities}=={0.45}, 'one opacity, whatever the colour'
    assert all(0.3<o<0.6 for _,o in opacities), 'a pane of glass, not a smudge and not a block'
