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
    BoolProperty,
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
    sequence_enabled: BoolProperty(
        name="Timeline Sequence Playback",
        default=False,
        description="Automatically load matching baked PLY frames when scrubbing or rendering animation",
    )
    sequence_start_sim_frame: IntProperty(
        name="First Sim Frame",
        default=48,
        min=1,
    )
    sequence_stride: IntProperty(
        name="Sim Frame Stride",
        default=2,
        min=1,
    )
    sequence_hero_mode: BoolProperty(name="Hero Mode", default=False)
    sequence_preview_mode: BoolProperty(name="Preview Mode", default=True)
    sequence_pond_blend_radius: FloatProperty(name="Pond Blend Radius", default=0.52)
    sequence_pond_blend_y: FloatProperty(name="Pond Blend Y", default=0.22)
    sequence_pond_impact_x: FloatProperty(name="Impact X", default=1.28)
    sequence_pond_impact_z: FloatProperty(name="Impact Z", default=0.40)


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
                                     voxel_size: float, to_mesh: bool,
                                     material,
                                     use_density_attr: bool = False,
                                     use_radius_attr: bool = False,
                                     threshold: float = 0.38,
                                     blend_center: tuple[float, float] | None = None,
                                     blend_radius: float = 0.0,
                                     blend_below_y: float = 0.0) -> None:
    mod = obj.modifiers.new(name=name, type="NODES")
    ng = bpy.data.node_groups.new(name=name, type="GeometryNodeTree")
    mod.node_group = ng

    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")

    n_in = ng.nodes.new("NodeGroupInput")
    n_out = ng.nodes.new("NodeGroupOutput")

    pts_socket = n_in.outputs["Geometry"]
    # Optional organic noise-feathered radial handoff: removes calm far-field
    # pool particles outside (blend_radius + noise) below blend_below_y so the
    # dynamic simulated splash merges seamlessly into a calm optical pond.
    if blend_center is not None and blend_radius > 0.0 and blend_below_y > 0.0:
        n_pos = ng.nodes.new("GeometryNodeInputPosition")
        n_sep = ng.nodes.new("ShaderNodeSeparateXYZ")
        ng.links.new(n_pos.outputs["Position"], n_sep.inputs["Vector"])

        # In object local space (Flowspan Y-up before +90 X rot): X=x, Y=up, Z=z
        n_comb = ng.nodes.new("ShaderNodeCombineXYZ")
        ng.links.new(n_sep.outputs["X"], n_comb.inputs["X"])
        ng.links.new(n_sep.outputs["Z"], n_comb.inputs["Y"])

        n_dist = ng.nodes.new("ShaderNodeVectorMath")
        n_dist.operation = "DISTANCE"
        n_dist.inputs[1].default_value = (blend_center[0], blend_center[1], 0.0)
        ng.links.new(n_comb.outputs["Vector"], n_dist.inputs[0])

        n_noise = ng.nodes.new("ShaderNodeTexNoise")
        n_noise.inputs["Scale"].default_value = 6.5
        n_noise.inputs["Detail"].default_value = 4.0
        ng.links.new(n_pos.outputs["Position"], n_noise.inputs["Vector"])
        n_namp = ng.nodes.new("ShaderNodeMath")
        n_namp.operation = "MULTIPLY"
        n_namp.inputs[1].default_value = 0.16
        ng.links.new(n_noise.outputs["Fac"], n_namp.inputs[0])

        n_dnoisy = ng.nodes.new("ShaderNodeMath")
        n_dnoisy.operation = "ADD"
        ng.links.new(n_dist.outputs["Value"], n_dnoisy.inputs[0])
        ng.links.new(n_namp.outputs["Value"], n_dnoisy.inputs[1])

        n_far = ng.nodes.new("ShaderNodeMath")
        n_far.operation = "GREATER_THAN"
        n_far.inputs[1].default_value = blend_radius
        ng.links.new(n_dnoisy.outputs["Value"], n_far.inputs[0])

        n_low = ng.nodes.new("ShaderNodeMath")
        n_low.operation = "LESS_THAN"
        n_low.inputs[1].default_value = blend_below_y
        ng.links.new(n_sep.outputs["Y"], n_low.inputs[0])

        n_both = ng.nodes.new("ShaderNodeMath")
        n_both.operation = "MULTIPLY"
        ng.links.new(n_far.outputs["Value"], n_both.inputs[0])
        ng.links.new(n_low.outputs["Value"], n_both.inputs[1])

        n_del = ng.nodes.new("GeometryNodeDeleteGeometry")
        n_del.domain = "POINT"
        ng.links.new(pts_socket, n_del.inputs["Geometry"])
        ng.links.new(n_both.outputs["Value"], n_del.inputs["Selection"])
        pts_socket = n_del.outputs["Geometry"]

    n_p2v = ng.nodes.new("GeometryNodePointsToVolume")
    n_p2v.resolution_mode = "VOXEL_SIZE"
    n_p2v.inputs["Voxel Size"].default_value = voxel_size
    n_p2v.inputs["Radius"].default_value = radius
    n_p2v.inputs["Density"].default_value = 1.0

    ng.links.new(pts_socket, n_p2v.inputs["Points"])

    if use_radius_attr:
        n_rad = ng.nodes.new("GeometryNodeInputNamedAttribute")
        n_rad.data_type = "FLOAT"
        n_rad.inputs["Name"].default_value = "radius"
        n_mul = ng.nodes.new("ShaderNodeMath")
        n_mul.operation = "MULTIPLY"
        n_mul.inputs[1].default_value = 2.0
        ng.links.new(n_rad.outputs["Attribute"], n_mul.inputs[0])
        if use_density_attr:
            # PointsToVolume's Density socket is a single scalar (not a field)
            # in Blender 4.2, so drive per-point volume footprint via Radius
            # scaled by sqrt(density) so dense plunge-pool mist is lush and
            # outer wisps taper smoothly.
            n_den = ng.nodes.new("GeometryNodeInputNamedAttribute")
            n_den.data_type = "FLOAT"
            n_den.inputs["Name"].default_value = "density"
            n_sqrt = ng.nodes.new("ShaderNodeMath")
            n_sqrt.operation = "SQRT"
            n_rmod = ng.nodes.new("ShaderNodeMath")
            n_rmod.operation = "MULTIPLY"
            n_mul.inputs[1].default_value = 2.5
            ng.links.new(n_den.outputs["Attribute"], n_sqrt.inputs[0])
            ng.links.new(n_mul.outputs["Value"], n_rmod.inputs[0])
            ng.links.new(n_sqrt.outputs["Value"], n_rmod.inputs[1])
            ng.links.new(n_rmod.outputs["Value"], n_p2v.inputs["Radius"])
        else:
            ng.links.new(n_mul.outputs["Value"], n_p2v.inputs["Radius"])

    if to_mesh:
        n_v2m = ng.nodes.new("GeometryNodeVolumeToMesh")
        n_v2m.inputs["Threshold"].default_value = threshold
        n_smooth = ng.nodes.new("GeometryNodeSetShadeSmooth")
        n_smooth.inputs["Shade Smooth"].default_value = True
        n_mat = ng.nodes.new("GeometryNodeSetMaterial")
        n_mat.inputs["Material"].default_value = material
        ng.links.new(n_p2v.outputs["Volume"], n_v2m.inputs["Volume"])
        ng.links.new(n_v2m.outputs["Mesh"], n_smooth.inputs["Geometry"])
        ng.links.new(n_smooth.outputs["Geometry"], n_mat.inputs["Geometry"])
        ng.links.new(n_mat.outputs["Geometry"], n_out.inputs["Geometry"])
        # Smooth out residual particle bumpiness on the meshed liquid surface.
        sm = obj.modifiers.new(name=f"{name}_Smooth", type="SMOOTH")
        sm.factor = 0.5
        sm.iterations = 3
    else:
        n_mat = ng.nodes.new("GeometryNodeSetMaterial")
        n_mat.inputs["Material"].default_value = material
        ng.links.new(n_p2v.outputs["Volume"], n_mat.inputs["Geometry"])
        ng.links.new(n_mat.outputs["Geometry"], n_out.inputs["Geometry"])


def _attach_spray_droplets_geonodes(
    obj, name: str, material, *,
    radius_scale: float = 1.0,
    blend_center: tuple[float, float] | None = None,
    blend_radius: float = 0.0,
    blend_below_y: float = 0.0,
) -> None:
    """Instances tiny refractive water/foam droplets scaled by each point's
    exported physical radius, with optional noisy radial pond fade."""
    mod = obj.modifiers.new(name=name, type="NODES")
    ng = bpy.data.node_groups.new(name=name, type="GeometryNodeTree")
    mod.node_group = ng

    ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")

    n_in = ng.nodes.new("NodeGroupInput")
    n_out = ng.nodes.new("NodeGroupOutput")
    pts_socket = n_in.outputs["Geometry"]

    if blend_center is not None and blend_radius > 0.0 and blend_below_y > 0.0:
        n_pos = ng.nodes.new("GeometryNodeInputPosition")
        n_sep = ng.nodes.new("ShaderNodeSeparateXYZ")
        ng.links.new(n_pos.outputs["Position"], n_sep.inputs["Vector"])
        n_comb = ng.nodes.new("ShaderNodeCombineXYZ")
        ng.links.new(n_sep.outputs["X"], n_comb.inputs["X"])
        ng.links.new(n_sep.outputs["Z"], n_comb.inputs["Y"])
        n_dist = ng.nodes.new("ShaderNodeVectorMath")
        n_dist.operation = "DISTANCE"
        n_dist.inputs[1].default_value = (blend_center[0], blend_center[1], 0.0)
        ng.links.new(n_comb.outputs["Vector"], n_dist.inputs[0])
        n_noise = ng.nodes.new("ShaderNodeTexNoise")
        n_noise.inputs["Scale"].default_value = 7.5
        n_noise.inputs["Detail"].default_value = 4.0
        ng.links.new(n_pos.outputs["Position"], n_noise.inputs["Vector"])
        n_namp = ng.nodes.new("ShaderNodeMath")
        n_namp.operation = "MULTIPLY"
        n_namp.inputs[1].default_value = 0.22
        ng.links.new(n_noise.outputs["Fac"], n_namp.inputs[0])
        n_dnoisy = ng.nodes.new("ShaderNodeMath")
        n_dnoisy.operation = "ADD"
        ng.links.new(n_dist.outputs["Value"], n_dnoisy.inputs[0])
        ng.links.new(n_namp.outputs["Value"], n_dnoisy.inputs[1])
        n_far = ng.nodes.new("ShaderNodeMath")
        n_far.operation = "GREATER_THAN"
        n_far.inputs[1].default_value = blend_radius
        ng.links.new(n_dnoisy.outputs["Value"], n_far.inputs[0])
        n_low = ng.nodes.new("ShaderNodeMath")
        n_low.operation = "LESS_THAN"
        n_low.inputs[1].default_value = blend_below_y
        ng.links.new(n_sep.outputs["Y"], n_low.inputs[0])
        n_both = ng.nodes.new("ShaderNodeMath")
        n_both.operation = "MULTIPLY"
        ng.links.new(n_far.outputs["Value"], n_both.inputs[0])
        ng.links.new(n_low.outputs["Value"], n_both.inputs[1])
        n_del = ng.nodes.new("GeometryNodeDeleteGeometry")
        n_del.domain = "POINT"
        ng.links.new(pts_socket, n_del.inputs["Geometry"])
        ng.links.new(n_both.outputs["Value"], n_del.inputs["Selection"])
        pts_socket = n_del.outputs["Geometry"]

    n_ico = ng.nodes.new("GeometryNodeMeshIcoSphere")
    n_ico.inputs["Radius"].default_value = 1.0
    n_ico.inputs["Subdivisions"].default_value = 1
    n_rad = ng.nodes.new("GeometryNodeInputNamedAttribute")
    n_rad.data_type = "FLOAT"
    n_rad.inputs["Name"].default_value = "radius"
    n_scale = ng.nodes.new("ShaderNodeMath")
    n_scale.operation = "MULTIPLY"
    n_scale.inputs[1].default_value = radius_scale
    n_inst = ng.nodes.new("GeometryNodeInstanceOnPoints")
    n_mat = ng.nodes.new("GeometryNodeSetMaterial")
    n_mat.inputs["Material"].default_value = material

    ng.links.new(pts_socket, n_inst.inputs["Points"])
    ng.links.new(n_ico.outputs["Mesh"], n_inst.inputs["Instance"])
    ng.links.new(n_rad.outputs["Attribute"], n_scale.inputs[0])
    ng.links.new(n_scale.outputs["Value"], n_inst.inputs["Scale"])
    ng.links.new(n_inst.outputs["Instances"], n_mat.inputs["Geometry"])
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
    hero_mode: BoolProperty(name="Hero Resolution", default=False)
    preview_mode: BoolProperty(name="Preview Mode", default=False)
    pond_blend_radius: FloatProperty(
        name="Pond Blend Radius (m)", default=0.0, min=0.0,
        description="If > 0, organically fades simulated calm-pool water beyond this radius from impact into an analytical pond",
    )
    pond_blend_y: FloatProperty(
        name="Pond Blend Height (m)", default=0.22, min=0.0,
    )
    pond_impact_x: FloatProperty(name="Impact X (m)", default=1.25)
    pond_impact_z: FloatProperty(name="Impact Z (m)", default=0.40)

    def execute(self, context):
        s = context.scene.flowspan
        cache_dir = Path(bpy.path.abspath(s.cache_dir))
        tag = f"{self.frame_index:04d}"

        water_ply = cache_dir / f"water_{tag}.ply"
        spray_ply = cache_dir / f"spray_{tag}.ply"
        mist_ply = cache_dir / f"mist_{tag}.ply"
        foam_ply = cache_dir / f"foam_{tag}.ply"

        # Physically based waterfall shader: clear refractive water on calm
        # horizontal pools, blending into bright aerated whitewater foam on
        # steep falling curtains with vertical streak modulation.
        water_mat = bpy.data.materials.get("FlowspanWater") or bpy.data.materials.new("FlowspanWater")
        water_mat.use_nodes = True
        wnt = water_mat.node_tree
        wnt.nodes.clear()
        w_out = wnt.nodes.new("ShaderNodeOutputMaterial")

        w_clear = wnt.nodes.new("ShaderNodeBsdfPrincipled")
        w_clear.inputs["Base Color"].default_value = (0.96, 0.99, 1.0, 1.0)
        w_clear.inputs["Roughness"].default_value = 0.015
        if "Transmission Weight" in w_clear.inputs:
            w_clear.inputs["Transmission Weight"].default_value = 0.96
        if "Coat Weight" in w_clear.inputs:
            w_clear.inputs["Coat Weight"].default_value = 0.5
        w_clear.inputs["IOR"].default_value = 1.333

        w_foam = wnt.nodes.new("ShaderNodeBsdfPrincipled")
        w_foam.inputs["Base Color"].default_value = (0.98, 0.99, 1.0, 1.0)
        w_foam.inputs["Roughness"].default_value = 0.22
        if "Subsurface Weight" in w_foam.inputs:
            w_foam.inputs["Subsurface Weight"].default_value = 0.45

        w_geom = wnt.nodes.new("ShaderNodeNewGeometry")
        w_sep = wnt.nodes.new("ShaderNodeSeparateXYZ")
        w_abs_nz = wnt.nodes.new("ShaderNodeMath")
        w_abs_nz.operation = "ABSOLUTE"
        w_inv_nz = wnt.nodes.new("ShaderNodeMath")
        w_inv_nz.operation = "SUBTRACT"
        w_inv_nz.inputs[0].default_value = 1.0

        # Vertical waterfall streaks via stretched 3D noise (low detail for
        # sleek ribbons rather than speckled beads).
        w_map = wnt.nodes.new("ShaderNodeMapping")
        w_map.inputs["Scale"].default_value = (14.0, 14.0, 1.2)
        w_noise = wnt.nodes.new("ShaderNodeTexNoise")
        w_noise.inputs["Scale"].default_value = 1.0
        w_noise.inputs["Detail"].default_value = 2.0
        w_noise.inputs["Roughness"].default_value = 0.55

        w_mix_fac = wnt.nodes.new("ShaderNodeMath")
        w_mix_fac.operation = "MULTIPLY"
        w_mix_fac.use_clamp = True
        w_ramp = wnt.nodes.new("ShaderNodeValToRGB")
        w_ramp.color_ramp.elements[0].position = 0.28
        w_ramp.color_ramp.elements[0].color = (0.0, 0.0, 0.0, 1.0)
        w_ramp.color_ramp.elements[1].position = 0.62
        w_ramp.color_ramp.elements[1].color = (0.90, 0.90, 0.90, 1.0)

        w_mix = wnt.nodes.new("ShaderNodeMixShader")
        w_abs = wnt.nodes.new("ShaderNodeVolumeAbsorption")
        w_abs.inputs["Color"].default_value = (0.15, 0.52, 0.58, 1.0)
        w_abs.inputs["Density"].default_value = 2.4

        wnt.links.new(w_geom.outputs["Normal"], w_sep.inputs["Vector"])
        wnt.links.new(w_sep.outputs["Z"], w_abs_nz.inputs[0])
        wnt.links.new(w_abs_nz.outputs["Value"], w_inv_nz.inputs[1])
        wnt.links.new(w_geom.outputs["Position"], w_map.inputs["Vector"])
        wnt.links.new(w_map.outputs["Vector"], w_noise.inputs["Vector"])
        wnt.links.new(w_inv_nz.outputs["Value"], w_mix_fac.inputs[0])
        wnt.links.new(w_noise.outputs["Fac"], w_mix_fac.inputs[1])
        wnt.links.new(w_mix_fac.outputs["Value"], w_ramp.inputs["Fac"])
        wnt.links.new(w_ramp.outputs["Color"], w_mix.inputs["Fac"])
        wnt.links.new(w_clear.outputs["BSDF"], w_mix.inputs[1])
        wnt.links.new(w_foam.outputs["BSDF"], w_mix.inputs[2])
        wnt.links.new(w_mix.outputs["Shader"], w_out.inputs["Surface"])
        wnt.links.new(w_abs.outputs["Volume"], w_out.inputs["Volume"])

        # Bright, forward-scattering Skogafoss-style volumetric mist driven by
        # the simulated MistField density attribute (dense at plunge pool,
        # fading smoothly to zero at outer edges).
        mist_mat = bpy.data.materials.get("FlowspanMist") or bpy.data.materials.new("FlowspanMist")
        mist_mat.use_nodes = True
        nt = mist_mat.node_tree
        nt.nodes.clear()
        n_out = nt.nodes.new("ShaderNodeOutputMaterial")
        n_vol = nt.nodes.new("ShaderNodeVolumePrincipled")
        n_vol.inputs["Color"].default_value = (0.98, 0.99, 1.0, 1.0)
        n_vol.inputs["Density"].default_value = 3.8
        n_vol.inputs["Anisotropy"].default_value = 0.60
        nt.links.new(n_vol.outputs["Volume"], n_out.inputs["Volume"])

        # Fine ballistic spray droplets rendered as tiny sparkling water beads.
        spray_mat = bpy.data.materials.get("FlowspanSpray") or bpy.data.materials.new("FlowspanSpray")
        spray_mat.use_nodes = True
        snt = spray_mat.node_tree
        snt.nodes.clear()
        s_out = snt.nodes.new("ShaderNodeOutputMaterial")
        s_bsdf = snt.nodes.new("ShaderNodeBsdfPrincipled")
        s_bsdf.inputs["Base Color"].default_value = (0.94, 0.97, 1.0, 1.0)
        s_bsdf.inputs["Roughness"].default_value = 0.12
        if "Transmission Weight" in s_bsdf.inputs:
            s_bsdf.inputs["Transmission Weight"].default_value = 0.65
        s_bsdf.inputs["IOR"].default_value = 1.333
        snt.links.new(s_bsdf.outputs["BSDF"], s_out.inputs["Surface"])

        def import_ply_raw(path: Path, obj_name: str):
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
            return obj

        if self.hero_mode:
            w_rad = 0.0070
            w_vox = 0.0030 if self.preview_mode else 0.0025
            m_rad, m_vox = 0.0225, 0.0075
        else:
            w_rad, w_vox = 0.0135, 0.0045
            m_rad, m_vox = 0.045, 0.015

        b_center = (self.pond_impact_x, self.pond_impact_z) if self.pond_blend_radius > 0.0 else None
        w_obj = import_ply_raw(water_ply, "FlowspanWaterSurface")
        if w_obj is not None:
            # Higher iso-threshold (0.62) keeps overlapping waterfall sheet
            # particles thick & continuous while automatically shrinking or
            # culling isolated single-particle marble droplets.
            _attach_points_to_volume_geonodes(
                w_obj, "FlowspanWaterSurface_GeoNodes", w_rad, w_vox, True,
                water_mat, threshold=0.62, blend_center=b_center,
                blend_radius=self.pond_blend_radius,
                blend_below_y=self.pond_blend_y)

        s_obj = import_ply_raw(spray_ply, "FlowspanSpray")
        if s_obj is not None:
            _attach_spray_droplets_geonodes(
                s_obj, "FlowspanSpray_GeoNodes", spray_mat,
                radius_scale=0.85, blend_center=b_center,
                blend_radius=self.pond_blend_radius + 0.12 if self.pond_blend_radius > 0.0 else 0.0,
                blend_below_y=self.pond_blend_y + 0.04)

        # Glistening aerated whitewater foam & micro-bubble particles riding on
        # top of the FLIP waterfall crests and churning plunge pool.
        foam_mat = bpy.data.materials.get("FlowspanWhitewaterFoam") or bpy.data.materials.new("FlowspanWhitewaterFoam")
        foam_mat.use_nodes = True
        fnt = foam_mat.node_tree
        fnt.nodes.clear()
        f_out = fnt.nodes.new("ShaderNodeOutputMaterial")
        f_bsdf = fnt.nodes.new("ShaderNodeBsdfPrincipled")
        f_bsdf.inputs["Base Color"].default_value = (0.98, 0.99, 1.0, 1.0)
        f_bsdf.inputs["Roughness"].default_value = 0.16
        if "Transmission Weight" in f_bsdf.inputs:
            f_bsdf.inputs["Transmission Weight"].default_value = 0.25
        if "Coat Weight" in f_bsdf.inputs:
            f_bsdf.inputs["Coat Weight"].default_value = 0.85
        if "Subsurface Weight" in f_bsdf.inputs:
            f_bsdf.inputs["Subsurface Weight"].default_value = 0.45
        f_bsdf.inputs["IOR"].default_value = 1.333
        fnt.links.new(f_bsdf.outputs["BSDF"], f_out.inputs["Surface"])

        m_obj = import_ply_raw(mist_ply, "FlowspanVolumetricMist")
        if m_obj is not None:
            _attach_points_to_volume_geonodes(
                m_obj, "FlowspanVolumetricMist_GeoNodes", m_rad, m_vox, False,
                mist_mat, use_density_attr=True, use_radius_attr=True)

        f_obj = import_ply_raw(foam_ply, "FlowspanWhitewaterFoam")
        if f_obj is not None:
            _attach_spray_droplets_geonodes(
                f_obj, "FlowspanWhitewaterFoam_GeoNodes", foam_mat,
                radius_scale=0.68, blend_center=b_center,
                blend_radius=self.pond_blend_radius + 0.14 if self.pond_blend_radius > 0.0 else 0.0,
                blend_below_y=self.pond_blend_y + 0.05)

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


def _flowspan_frame_change_handler(scene):
    """Loads the matching Flowspan PLY frame on every timeline step when
    sequence_enabled is active (works in both UI scrubbing and Cycles render)."""
    s = getattr(scene, "flowspan", None)
    if s is None or not s.sequence_enabled:
        return
    sim_frame = s.sequence_start_sim_frame + (scene.frame_current - 1) * s.sequence_stride
    bpy.ops.flowspan.import_frame(
        frame_index=sim_frame,
        hero_mode=s.sequence_hero_mode,
        preview_mode=s.sequence_preview_mode,
        pond_blend_radius=s.sequence_pond_blend_radius,
        pond_blend_y=s.sequence_pond_blend_y,
        pond_impact_x=s.sequence_pond_impact_x,
        pond_impact_z=s.sequence_pond_impact_z,
    )


def register():
    for cls in CLASSES:
        bpy.utils.register_class(cls)
    bpy.types.Scene.flowspan = bpy.props.PointerProperty(type=FlowspanSettings)
    if _flowspan_frame_change_handler not in bpy.app.handlers.frame_change_pre:
        bpy.app.handlers.frame_change_pre.append(_flowspan_frame_change_handler)


def unregister():
    if _flowspan_frame_change_handler in bpy.app.handlers.frame_change_pre:
        bpy.app.handlers.frame_change_pre.remove(_flowspan_frame_change_handler)
    del bpy.types.Scene.flowspan
    for cls in reversed(CLASSES):
        bpy.utils.unregister_class(cls)


if __name__ == "__main__":
    register()
