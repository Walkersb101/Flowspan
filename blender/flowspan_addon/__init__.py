bl_info = {
    "name": "Flowspan Fluid & Mist Bridge",
    "author": "Flowspan",
    "version": (0, 1, 0),
    "blender": (4, 0, 0),
    "location": "View3D > Sidebar > Flowspan",
    "description": "Export OBJ colliders, bake Flowspan FLIP/APIC + LBM + Spray + Volumetric Mist, and import caches into Blender",
    "category": "Physics",
}

import os
import subprocess
from pathlib import Path
import bpy
from bpy.props import (
    FloatProperty,
    IntProperty,
    StringProperty,
)


class FlowspanSettings(bpy.types.PropertyGroup):
    binary_path: StringProperty(
        name="Flowspan Binary",
        description="Path to flowspan_waterfall executable",
        default="./build/headless-release/flowspan_waterfall",
        subtype="FILE_PATH",
    )
    cache_dir: StringProperty(
        name="Cache Dir",
        description="Directory for OBJ collider and baked PLY caches",
        default="//flowspan_cache",
        subtype="DIR_PATH",
    )
    collider_object: StringProperty(
        name="Collider Mesh",
        description="Name of the Blender mesh object to export as cliff/collider OBJ",
        default="CliffFace",
    )
    frames: IntProperty(
        name="Frames",
        description="Number of simulation frames to bake",
        default=120,
        min=1,
        max=2000,
    )
    dt_s: FloatProperty(
        name="Frame dt (s)",
        description="Simulation time per frame (s)",
        default=1.0 / 60.0,
        min=0.001,
        max=0.05,
    )
    wind_x: FloatProperty(
        name="Wind X (m/s^2)",
        description="LBM air wind acceleration along +X",
        default=1.8,
        min=-12.0,
        max=12.0,
    )


def _export_collider_obj(obj_name: str, out_path: Path) -> None:
    obj = bpy.data.objects.get(obj_name)
    if obj is None:
        raise RuntimeError(f"Collider object '{obj_name}' not found")
    bpy.ops.object.select_all(action="DESELECT")
    obj.select_set(True)
    bpy.context.view_layer.objects.active = obj
    out_path.parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.obj_export(
        filepath=str(out_path),
        export_selected_objects=True,
        export_triangulated_mesh=True,
        forward_axis="NEGATIVE_Z",
        up_axis="Y",
    )


def _attach_points_to_volume_geonodes(obj, name: str, radius: float,
                                     to_mesh: bool, material) -> None:
    mod = obj.modifiers.new(name=name, type="NODES")
    ng = bpy.data.node_groups.new(name=name, type="GeometryNodeTree")
    mod.node_group = ng

    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")

    n_in = ng.nodes.new("NodeGroupInput")
    n_out = ng.nodes.new("NodeGroupOutput")
    n_p2v = ng.nodes.new("GeometryNodePointsToVolume")
    n_p2v.resolution_mode = "VOXEL_SIZE"
    n_p2v.inputs["Voxel Size"].default_value = radius * 0.6
    n_p2v.inputs["Radius"].default_value = radius
    n_p2v.inputs["Density"].default_value = 1.0

    ng.links.new(n_in.outputs["Geometry"], n_p2v.inputs["Points"])

    if to_mesh:
        n_v2m = ng.nodes.new("GeometryNodeVolumeToMesh")
        n_v2m.inputs["Threshold"].default_value = 0.25
        n_mat = ng.nodes.new("GeometryNodeSetMaterial")
        n_mat.inputs["Material"].default_value = material
        ng.links.new(n_p2v.outputs["Volume"], n_v2m.inputs["Volume"])
        ng.links.new(n_v2m.outputs["Mesh"], n_mat.inputs["Geometry"])
        ng.links.new(n_mat.outputs["Geometry"], n_out.inputs["Geometry"])
    else:
        n_mat = ng.nodes.new("GeometryNodeSetMaterial")
        n_mat.inputs["Material"].default_value = material
        ng.links.new(n_p2v.outputs["Volume"], n_mat.inputs["Geometry"])
        ng.links.new(n_mat.outputs["Geometry"], n_out.inputs["Geometry"])


class FLOWSPAN_OT_bake(bpy.types.Operator):
    bl_idname = "flowspan.bake"
    bl_label = "Export Collider & Bake"
    bl_description = "Export collider OBJ and run flowspan_waterfall headless bake"

    def execute(self, context):
        s = context.scene.flowspan
        cache_dir = Path(bpy.path.abspath(s.cache_dir))
        collider_path = cache_dir / "collider.obj"
        try:
            _export_collider_obj(s.collider_object, collider_path)
            cmd = [
                bpy.path.abspath(s.binary_path),
                "--collider", str(collider_path),
                "--out-dir", str(cache_dir),
                "--frames", str(s.frames),
                "--dt", f"{s.dt_s:.6f}",
                "--wind-x", f"{s.wind_x:.3f}",
            ]
            subprocess.run(cmd, check=True)
        except Exception as exc:
            self.report({"ERROR"}, f"Flowspan bake failed: {exc}")
            return {"CANCELLED"}
        self.report({"INFO"}, f"Flowspan baked {s.frames} frames to {cache_dir}")
        return {"FINISHED"}


class FLOWSPAN_OT_import_frame(bpy.types.Operator):
    bl_idname = "flowspan.import_frame"
    bl_label = "Import Latest Baked Frame"
    bl_description = "Import water, spray, and volumetric mist PLY caches into Blender"

    frame_index: IntProperty(name="Frame", default=120, min=0)

    def execute(self, context):
        s = context.scene.flowspan
        cache_dir = Path(bpy.path.abspath(s.cache_dir))
        tag = f"{self.frame_index:04d}"

        water_ply = cache_dir / f"water_{tag}.ply"
        spray_ply = cache_dir / f"spray_{tag}.ply"
        mist_ply = cache_dir / f"mist_{tag}.ply"

        # Create/reuse materials.
        water_mat = bpy.data.materials.get("FlowspanWater") or bpy.data.materials.new("FlowspanWater")
        water_mat.use_nodes = True
        bsdf = water_mat.node_tree.nodes.get("Principled BSDF")
        if bsdf:
            bsdf.inputs["Base Color"].default_value = (0.18, 0.52, 0.72, 1.0)
            bsdf.inputs["Roughness"].default_value = 0.06
            if "Transmission Weight" in bsdf.inputs:
                bsdf.inputs["Transmission Weight"].default_value = 0.85
            bsdf.inputs["IOR"].default_value = 1.333

        mist_mat = bpy.data.materials.get("FlowspanMist") or bpy.data.materials.new("FlowspanMist")
        mist_mat.use_nodes = True
        nt = mist_mat.node_tree
        nt.nodes.clear()
        n_out = nt.nodes.new("ShaderNodeOutputMaterial")
        n_vol = nt.nodes.new("ShaderNodeVolumePrincipled")
        n_vol.inputs["Color"].default_value = (0.95, 0.98, 1.0, 1.0)
        n_vol.inputs["Density"].default_value = 0.55
        n_vol.inputs["Anisotropy"].default_value = 0.55
        nt.links.new(n_vol.outputs["Volume"], n_out.inputs["Volume"])

        spray_mat = bpy.data.materials.get("FlowspanSpray") or bpy.data.materials.new("FlowspanSpray")
        spray_mat.use_nodes = True
        s_bsdf = spray_mat.node_tree.nodes.get("Principled BSDF")
        if s_bsdf:
            s_bsdf.inputs["Base Color"].default_value = (0.92, 0.96, 1.0, 1.0)
            s_bsdf.inputs["Roughness"].default_value = 0.35

        def import_ply(path: Path, obj_name: str, radius: float, to_mesh: bool, mat):
            if not path.exists():
                return None
            old = bpy.data.objects.get(obj_name)
            if old is not None:
                bpy.data.objects.remove(old, do_unlink=True)
            bpy.ops.wm.ply_import(filepath=str(path))
            obj = bpy.context.active_object
            obj.name = obj_name
            # Flowspan uses Y-up; rotate +90 deg around X for Blender Z-up.
            obj.rotation_euler = (1.5707963, 0.0, 0.0)
            _attach_points_to_volume_geonodes(obj, f"{obj_name}_GeoNodes", radius, to_mesh, mat)
            return obj

        import_ply(water_ply, "FlowspanWaterSurface", 0.038, True, water_mat)
        import_ply(spray_ply, "FlowspanSpray", 0.008, True, spray_mat)
        import_ply(mist_ply, "FlowspanVolumetricMist", 0.13, False, mist_mat)

        self.report({"INFO"}, f"Imported Flowspan frame {tag}")
        return {"FINISHED"}


class FLOWSPAN_PT_panel(bpy.types.Panel):
    bl_label = "Flowspan"
    bl_idname = "FLOWSPAN_PT_panel"
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = "Flowspan"

    def draw(self, context):
        layout = self.layout
        s = context.scene.flowspan
        layout.prop(s, "binary_path")
        layout.prop(s, "cache_dir")
        layout.prop(s, "collider_object")
        layout.prop(s, "frames")
        layout.prop(s, "dt_s")
        layout.prop(s, "wind_x")
        layout.operator("flowspan.bake", icon="PLAY")
        op = layout.operator("flowspan.import_frame", icon="IMPORT")
        op.frame_index = s.frames


CLASSES = (FlowspanSettings, FLOWSPAN_OT_bake, FLOWSPAN_OT_import_frame, FLOWSPAN_PT_panel)


def register():
    for cls in CLASSES:
        bpy.utils.register_class(cls)
    bpy.types.Scene.flowspan = bpy.props.PointerProperty(type=FlowspanSettings)


def unregister():
    del bpy.types.Scene.flowspan
    for cls in reversed(CLASSES):
        bpy.utils.unregister_class(cls)


if __name__ == "__main__":
    register()
