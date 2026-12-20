"""Build minimal two-layer parser inputs. Synthetic data only, never send to a printer."""
import argparse
import json
from pathlib import Path
from zipfile import ZipFile


class Sample:
    def __init__(self, folder):
        self.work = folder
        self.config = dict(printer_model="Synthetic", curr_bed_type="TestBed",
                           printer_settings_id="Test", extruder_nozzle_count="1", print_settings_id="Fine", layer_height=".2",
                           initial_layer_print_height=".2", printable_height="180", raft_layers="0",
                           printable_area=["0x0", "180x0", "180x180", "0x180"], bed_exclude_area=[],
                           print_sequence="by layer", wall_loops="2", sparse_infill_density="15%",
                           filament_ids=["A"], filament_colour=["#FFFFFF"], filament_settings_id=["PLA"],
                           filament_nozzle_map=["0"], nozzle_diameter=["0.4"], filament_density=["1.24"],
                           filament_diameter=["1.75"], filament_max_volumetric_speed=["10"],
                           slow_down_for_layer_cooling=["1"], slow_down_layer_time=["3"])
        obj = dict(id=1, total_predication=10, filament_change_times=0, objects=[dict(name="Bar")],
                   filaments=[dict(id=1, filament_id="A", total_used_g=.01, main_used_g=.01)])
        self.doc = dict(return_code=0, layer_height=.200000003, wall_loops=2, sparse_infill_density=15,
                        plate_index=0, sliced_plates=[obj])
        self.project = self.work/"sample.3mf"
        self.make_project()
        self.code = ("; BambuStudio 02.09.02.65\n; total layer number: 2\n; total filament weight [g] : .01\n"
                     + "".join(f"; {k} = {','.join(v) if isinstance(v, list) else v}\n"
                               for k, v in self.config.items()) + """G90
M83
T0
G1 X1 Y1 Z.2 F60
; CHANGE_LAYER
; Z_HEIGHT: .2
; LAYER_HEIGHT: .2
; OBJECT_ID: 77
; FEATURE: Outer wall
; LINE_WIDTH: 1
G1 X2 E.1
G1 X8
G1 X9 E.1
; CHANGE_LAYER
; Z_HEIGHT: .4
; LAYER_HEIGHT: .2
; OBJECT_ID: 77
G1 X1 Y1 Z.4
; FEATURE: Bridge
; LINE_WIDTH: 1
G1 X5 E.5
G1 X9 E.5""" + "\n; MACHINE_END_GCODE_START\n")

    def make_project(self, slot=1, ids=(1,)):
        vertices = [(x, y, z) for z in [0, .4] for x, y in [(1, .5), (9, .5), (9, 1.5), (1, 1.5)]]
        faces = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7)]
        for i in range(4):
            n = (i+1) % 4
            faces.extend([(i, n, n+4), (i, n+4, i+4)])
        v = "".join(f'<vertex x="{x}" y="{y}" z="{z}"/>' for x, y, z in vertices)
        t = "".join(f'<triangle v1="{x}" v2="{y}" v3="{z}"/>' for x, y, z in faces)
        plates = "".join(f'<plate><metadata key="plater_id" value="{i}"/><model_instance>'
                         '<metadata key="object_id" value="7"/><metadata key="identify_id" value="77"/>'
                         '</model_instance></plate>' for i in ids)
        with ZipFile(self.project, "w") as z:
            z.writestr("Metadata/project_settings.config", json.dumps(self.config))
            z.writestr("Metadata/model_settings.config",
                       '<config><object id="7"><metadata key="name" value="Bar"/>'
                       f'<metadata key="extruder" value="{slot}"/></object>{plates}</config>')
            z.writestr("3D/3dmodel.model", '<model><resources><object id="7"><mesh>'
                       f'<vertices>{v}</vertices><triangles>{t}</triangles></mesh></object>'
                       '</resources><build><item objectid="7"/></build></model>')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="新規出力先")
    args = parser.parse_args()
    try:
        args.folder.mkdir(parents=True, exist_ok=False)
        sample = Sample(args.folder)
        (args.folder / "result.json").write_text(json.dumps(sample.doc, indent=2), encoding="utf8")
        (args.folder / "paths.txt").write_text(sample.code, encoding="utf8")
    except OSError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
