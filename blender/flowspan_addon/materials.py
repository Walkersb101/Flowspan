"""Reusable physically based environment & water-contact material helpers for
Flowspan Blender scenes.

Every helper is parameterized by physical world-space coordinates (water level,
impact point, texture paths) so any scene (waterfall, canyon river, coastal
cliff, basin) can reuse the same wet-rock, shoreline-contact, optical-depth
water, and grounded-boulder workflows without one-off shader duplication.
"""

from pathlib import Path
import math
import random
import bpy


def build_wet_rock_material(
    name: str,
    tex_dir: Path,
    water_level_z: float,
    impact_center: tuple[float, float, float],
    *,
    hue: float = 0.488,
    saturation: float = 0.96,
    value: float = 0.66,
    tex_scale: float = 0.72,
    wet_darken: float = 0.38,
    wet_roughness: float = 0.14,
    disp_scale: float = 0.032,
):
    """Builds a world-space box-projected PBR rock shader with:
    - Consistent world-space texel density across cliffs and scaled boulders
    - Noise-broken wet waterline band above water_level_z
    - Vertical wet splash zone rising behind impact_center
    - Subtle low-frequency strata color variation & desert-varnish streaks
    - True Cycles displacement when Displacement.jpg is present
    """
    mat = bpy.data.materials.get(name) or bpy.data.materials.new(name)
    mat.use_nodes = True
    nt = mat.node_tree
    nt.nodes.clear()

    n_out = nt.nodes.new("ShaderNodeOutputMaterial")
    n_bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
    n_geom = nt.nodes.new("ShaderNodeNewGeometry")

    # World-space mapping so scaled boulders and cliffs share identical texel
    # density (prevents stretched textures on small rocks).
    n_map = nt.nodes.new("ShaderNodeMapping")
    n_map.inputs["Scale"].default_value = (tex_scale, tex_scale, tex_scale)
    nt.links.new(n_geom.outputs["Position"], n_map.inputs["Vector"])

    # --- Wetness mask: max(waterline_band, vertical_splash_zone) ---
    n_sep = nt.nodes.new("ShaderNodeSeparateXYZ")
    nt.links.new(n_geom.outputs["Position"], n_sep.inputs["Vector"])

    # Noise breakup for waterline height (~2 cm organic irregularity).
    n_wn = nt.nodes.new("ShaderNodeTexNoise")
    n_wn.inputs["Scale"].default_value = 18.0
    n_wn.inputs["Detail"].default_value = 5.0
    nt.links.new(n_geom.outputs["Position"], n_wn.inputs["Vector"])
    n_wn_amp = nt.nodes.new("ShaderNodeMath")
    n_wn_amp.operation = "MULTIPLY"
    n_wn_amp.inputs[1].default_value = 0.045
    nt.links.new(n_wn.outputs["Fac"], n_wn_amp.inputs[0])
    n_z_jit = nt.nodes.new("ShaderNodeMath")
    n_z_jit.operation = "SUBTRACT"
    nt.links.new(n_sep.outputs["Z"], n_z_jit.inputs[0])
    nt.links.new(n_wn_amp.outputs["Value"], n_z_jit.inputs[1])

    n_wline = nt.nodes.new("ShaderNodeMapRange")
    n_wline.inputs["From Min"].default_value = water_level_z - 0.01
    n_wline.inputs["From Max"].default_value = water_level_z + 0.09
    n_wline.inputs["To Min"].default_value = 1.0
    n_wline.inputs["To Max"].default_value = 0.0
    n_wline.clamp = True
    nt.links.new(n_z_jit.outputs["Value"], n_wline.inputs["Value"])

    # Splash zone: distance from impact_center stretched vertically in Z so
    # mist & rebound darken the sandstone behind and beside the falling water.
    n_sub = nt.nodes.new("ShaderNodeVectorMath")
    n_sub.operation = "SUBTRACT"
    n_sub.inputs[1].default_value = (
        impact_center[0], impact_center[1], impact_center[2] + 0.30
    )
    n_stretch = nt.nodes.new("ShaderNodeVectorMath")
    n_stretch.operation = "MULTIPLY"
    n_stretch.inputs[1].default_value = (1.15, 1.35, 0.52)
    n_len = nt.nodes.new("ShaderNodeVectorMath")
    n_len.operation = "LENGTH"
    nt.links.new(n_geom.outputs["Position"], n_sub.inputs[0])
    nt.links.new(n_sub.outputs["Vector"], n_stretch.inputs[0])
    nt.links.new(n_stretch.outputs["Vector"], n_len.inputs[0])

    n_splash = nt.nodes.new("ShaderNodeMapRange")
    n_splash.inputs["From Min"].default_value = 0.30
    n_splash.inputs["From Max"].default_value = 0.78
    n_splash.inputs["To Min"].default_value = 0.92
    n_splash.inputs["To Max"].default_value = 0.0
    n_splash.clamp = True
    nt.links.new(n_len.outputs["Value"], n_splash.inputs["Value"])

    n_wet = nt.nodes.new("ShaderNodeMath")
    n_wet.operation = "MAXIMUM"
    n_wet.use_clamp = True
    nt.links.new(n_wline.outputs["Result"], n_wet.inputs[0])
    nt.links.new(n_splash.outputs["Result"], n_wet.inputs[1])

    # --- Base Color: PBR diffuse + low-freq strata/varnish + wetness darkening ---
    diff_path = tex_dir / "Diffuse.jpg"
    nor_path = tex_dir / "nor_gl.jpg"
    rough_path = tex_dir / "Rough.jpg"
    disp_path = tex_dir / "Displacement.jpg"

    if diff_path.exists():
        n_diff = nt.nodes.new("ShaderNodeTexImage")
        n_diff.image = bpy.data.images.load(str(diff_path), check_existing=True)
        n_diff.projection = "BOX"
        n_diff.projection_blend = 0.28
        nt.links.new(n_map.outputs["Vector"], n_diff.inputs["Vector"])

        n_hsv = nt.nodes.new("ShaderNodeHueSaturation")
        n_hsv.inputs["Hue"].default_value = hue
        n_hsv.inputs["Saturation"].default_value = saturation
        n_hsv.inputs["Value"].default_value = value
        nt.links.new(n_diff.outputs["Color"], n_hsv.inputs["Color"])

        # Subtle vertical desert-varnish streaks to break up horizontal tiling.
        n_vmap = nt.nodes.new("ShaderNodeMapping")
        n_vmap.inputs["Scale"].default_value = (3.5, 3.5, 0.35)
        n_vnoise = nt.nodes.new("ShaderNodeTexNoise")
        n_vnoise.inputs["Scale"].default_value = 1.6
        n_vnoise.inputs["Detail"].default_value = 4.0
        n_vramp = nt.nodes.new("ShaderNodeValToRGB")
        n_vramp.color_ramp.elements[0].position = 0.35
        n_vramp.color_ramp.elements[0].color = (0.72, 0.70, 0.68, 1.0)
        n_vramp.color_ramp.elements[1].position = 0.68
        n_vramp.color_ramp.elements[1].color = (1.05, 1.02, 0.98, 1.0)
        nt.links.new(n_geom.outputs["Position"], n_vmap.inputs["Vector"])
        nt.links.new(n_vmap.outputs["Vector"], n_vnoise.inputs["Vector"])
        nt.links.new(n_vnoise.outputs["Fac"], n_vramp.inputs["Fac"])

        n_varnish = nt.nodes.new("ShaderNodeMix")
        n_varnish.data_type = "RGBA"
        n_varnish.blend_type = "MULTIPLY"
        n_varnish.inputs[0].default_value = 0.65
        nt.links.new(n_hsv.outputs["Color"], n_varnish.inputs[6])
        nt.links.new(n_vramp.outputs["Color"], n_varnish.inputs[7])

        # Wet darkening (water fills micro-pores, darkening albedo ~55%).
        n_wdark = nt.nodes.new("ShaderNodeMix")
        n_wdark.data_type = "RGBA"
        n_wdark.blend_type = "MULTIPLY"
        n_wdark.inputs[7].default_value = (wet_darken, wet_darken * 0.92, wet_darken * 0.88, 1.0)
        nt.links.new(n_wet.outputs["Value"], n_wdark.inputs[0])
        nt.links.new(n_varnish.outputs[2], n_wdark.inputs[6])
        nt.links.new(n_wdark.outputs[2], n_bsdf.inputs["Base Color"])
    else:
        n_bsdf.inputs["Base Color"].default_value = (0.36, 0.16, 0.10, 1.0)

    # --- Roughness: dry matte sandstone vs glossy wet waterline/splash ---
    if rough_path.exists():
        n_rough = nt.nodes.new("ShaderNodeTexImage")
        n_rough.image = bpy.data.images.load(str(rough_path), check_existing=True)
        n_rough.image.colorspace_settings.name = "Non-Color"
        n_rough.projection = "BOX"
        n_rough.projection_blend = 0.28
        nt.links.new(n_map.outputs["Vector"], n_rough.inputs["Vector"])

        n_rmix = nt.nodes.new("ShaderNodeMix")
        n_rmix.data_type = "FLOAT"
        n_rmix.inputs[3].default_value = wet_roughness
        nt.links.new(n_wet.outputs["Value"], n_rmix.inputs[0])
        nt.links.new(n_rough.outputs["Color"], n_rmix.inputs[2])
        nt.links.new(n_rmix.outputs[0], n_bsdf.inputs["Roughness"])
    else:
        n_bsdf.inputs["Roughness"].default_value = 0.78

    if nor_path.exists():
        n_nor_tex = nt.nodes.new("ShaderNodeTexImage")
        n_nor_tex.image = bpy.data.images.load(str(nor_path), check_existing=True)
        n_nor_tex.image.colorspace_settings.name = "Non-Color"
        n_nor_tex.projection = "BOX"
        n_nor_tex.projection_blend = 0.28
        nt.links.new(n_map.outputs["Vector"], n_nor_tex.inputs["Vector"])
        n_nmap = nt.nodes.new("ShaderNodeNormalMap")
        n_nmap.inputs["Strength"].default_value = 1.15
        nt.links.new(n_nor_tex.outputs["Color"], n_nmap.inputs["Color"])
        nt.links.new(n_nmap.outputs["Normal"], n_bsdf.inputs["Normal"])

    if disp_path.exists():
        n_disp_tex = nt.nodes.new("ShaderNodeTexImage")
        n_disp_tex.image = bpy.data.images.load(str(disp_path), check_existing=True)
        n_disp_tex.image.colorspace_settings.name = "Non-Color"
        n_disp_tex.projection = "BOX"
        n_disp_tex.projection_blend = 0.28
        nt.links.new(n_map.outputs["Vector"], n_disp_tex.inputs["Vector"])
        n_disp_node = nt.nodes.new("ShaderNodeDisplacement")
        n_disp_node.inputs["Midlevel"].default_value = 0.5
        n_disp_node.inputs["Scale"].default_value = disp_scale
        nt.links.new(n_disp_tex.outputs["Color"], n_disp_node.inputs["Height"])
        nt.links.new(n_disp_node.outputs["Displacement"], n_out.inputs["Displacement"])
        mat.displacement_method = "BOTH"

    nt.links.new(n_bsdf.outputs["BSDF"], n_out.inputs["Surface"])
    return mat


def build_natural_water_pond(
    name: str,
    center: tuple[float, float, float],
    size: float,
    impact_center: tuple[float, float, float],
    terrain_obj,
    *,
    subdivisions: int = 96,
    absorption_color: tuple[float, float, float] = (0.28, 0.88, 0.74),
    absorption_density: float = 0.55,
):
    """Creates a closed, optically deep water pond with:
    - True Volume Absorption (crystal-clear shallow edges showing submerged
      rocks, deepening smoothly to emerald-teal in the center)
    - Geometry Proximity `shore_dist` attribute against terrain_obj for subtle
      intermittent shoreline foam pockets (never a cartoon outline)
    - Radially decaying choppy impact ripples (turbulent near impact_center,
      glassy reflective near far banks)
    - Flow-stretched lacy impact whitewater foam
    """
    bpy.ops.mesh.primitive_grid_add(
        x_subdivisions=subdivisions, y_subdivisions=subdivisions,
        size=size, location=center,
    )
    pond = bpy.context.active_object
    pond.name = name
    pmesh = pond.data
    for v in pmesh.vertices:
        wx = center[0] + v.co.x
        wy = center[1] + v.co.y
        r = math.hypot(wx - impact_center[0], wy - impact_center[1])
        ang = math.atan2(wy - impact_center[1], wx - impact_center[0])
        v.co.z = (
            0.004 * math.sin(24.0 * r + 1.8 * math.sin(3.0 * ang)) +
            0.003 * math.sin(19.0 * wx + 13.0 * wy) +
            0.0025 * math.cos(29.0 * wx - 23.0 * wy)
        ) * math.exp(-0.85 * r)
    pmesh.update()
    for p in pmesh.polygons:
        p.use_smooth = True

    # Store distance-to-terrain (`shore_dist`) via Geometry Nodes Proximity so
    # the shader can place intermittent shoreline foam pockets at real contact.
    if terrain_obj is not None:
        gmod = pond.modifiers.new(name="ShoreProximity", type="NODES")
        ng = bpy.data.node_groups.new(name=f"{name}_ShoreProx", type="GeometryNodeTree")
        gmod.node_group = ng
        ng.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
        ng.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
        n_in = ng.nodes.new("NodeGroupInput")
        n_out = ng.nodes.new("NodeGroupOutput")
        n_obj = ng.nodes.new("GeometryNodeObjectInfo")
        n_obj.inputs["Object"].default_value = terrain_obj
        n_obj.transform_space = "RELATIVE"
        n_prox = ng.nodes.new("GeometryNodeProximity")
        n_prox.target_element = "FACES"
        n_store = ng.nodes.new("GeometryNodeStoreNamedAttribute")
        n_store.data_type = "FLOAT"
        n_store.domain = "POINT"
        n_store.inputs["Name"].default_value = "shore_dist"
        ng.links.new(n_obj.outputs["Geometry"], n_prox.inputs["Geometry"])
        ng.links.new(n_in.outputs["Geometry"], n_store.inputs["Geometry"])
        ng.links.new(n_prox.outputs["Distance"], n_store.inputs["Value"])
        ng.links.new(n_store.outputs["Geometry"], n_out.inputs["Geometry"])

    # Close the pond into a deep slab below the basin floor so Cycles Volume
    # Absorption computes physically accurate shallow-to-deep optical depth!
    solid = pond.modifiers.new(name="PondOpticalDepth", type="SOLIDIFY")
    solid.thickness = 0.45
    solid.offset = -1.0  # extrude downward below water surface

    mat = bpy.data.materials.get(f"{name}_Mat") or bpy.data.materials.new(f"{name}_Mat")
    mat.use_nodes = True
    pnt = mat.node_tree
    pnt.nodes.clear()
    p_out = pnt.nodes.new("ShaderNodeOutputMaterial")
    p_geom = pnt.nodes.new("ShaderNodeNewGeometry")

    # Crystal-clear refractive water surface (color comes from Volume Absorption!).
    p_clear = pnt.nodes.new("ShaderNodeBsdfPrincipled")
    p_clear.inputs["Base Color"].default_value = (0.98, 1.0, 0.99, 1.0)
    p_clear.inputs["Roughness"].default_value = 0.015
    if "Transmission Weight" in p_clear.inputs:
        p_clear.inputs["Transmission Weight"].default_value = 1.0
    if "Coat Weight" in p_clear.inputs:
        p_clear.inputs["Coat Weight"].default_value = 0.0
    p_clear.inputs["IOR"].default_value = 1.28

    # Radially decaying ripple normal bump (turbulent near impact, glassy far).
    p_dist = pnt.nodes.new("ShaderNodeVectorMath")
    p_dist.operation = "DISTANCE"
    p_dist.inputs[1].default_value = impact_center
    pnt.links.new(p_geom.outputs["Position"], p_dist.inputs[0])

    p_rip_fall = pnt.nodes.new("ShaderNodeMapRange")
    p_rip_fall.inputs["From Min"].default_value = 0.15
    p_rip_fall.inputs["From Max"].default_value = 1.40
    p_rip_fall.inputs["To Min"].default_value = 0.24
    p_rip_fall.inputs["To Max"].default_value = 0.03
    p_rip_fall.clamp = True
    pnt.links.new(p_dist.outputs["Value"], p_rip_fall.inputs["Value"])

    p_rip_noise = pnt.nodes.new("ShaderNodeTexNoise")
    p_rip_noise.inputs["Scale"].default_value = 28.0
    p_rip_noise.inputs["Detail"].default_value = 6.0
    p_rip_noise.inputs["Roughness"].default_value = 0.55
    p_bump = pnt.nodes.new("ShaderNodeBump")
    p_bump.inputs["Distance"].default_value = 0.012
    pnt.links.new(p_geom.outputs["Position"], p_rip_noise.inputs["Vector"])
    pnt.links.new(p_rip_fall.outputs["Result"], p_bump.inputs["Strength"])
    pnt.links.new(p_rip_noise.outputs["Fac"], p_bump.inputs["Height"])
    pnt.links.new(p_bump.outputs["Normal"], p_clear.inputs["Normal"])

    # Lacy aerated whitewater foam (impact ring + intermittent shoreline pockets).
    p_foam = pnt.nodes.new("ShaderNodeBsdfPrincipled")
    p_foam.inputs["Base Color"].default_value = (0.97, 0.99, 1.0, 1.0)
    p_foam.inputs["Roughness"].default_value = 0.26
    if "Subsurface Weight" in p_foam.inputs:
        p_foam.inputs["Subsurface Weight"].default_value = 0.35

    # Flow-stretched impact foam noise.
    p_fmap = pnt.nodes.new("ShaderNodeMapping")
    p_fmap.inputs["Scale"].default_value = (0.55, 1.0, 1.0)
    p_fnoise = pnt.nodes.new("ShaderNodeTexNoise")
    p_fnoise.inputs["Scale"].default_value = 22.0
    p_fnoise.inputs["Detail"].default_value = 7.0
    p_fnoise.inputs["Roughness"].default_value = 0.65
    pnt.links.new(p_geom.outputs["Position"], p_fmap.inputs["Vector"])
    pnt.links.new(p_fmap.outputs["Vector"], p_fnoise.inputs["Vector"])

    p_inv_r = pnt.nodes.new("ShaderNodeMapRange")
    p_inv_r.inputs["From Min"].default_value = 0.16
    p_inv_r.inputs["From Max"].default_value = 0.78
    p_inv_r.inputs["To Min"].default_value = 1.0
    p_inv_r.inputs["To Max"].default_value = 0.0
    p_inv_r.clamp = True
    pnt.links.new(p_dist.outputs["Value"], p_inv_r.inputs["Value"])

    p_imp_foam = pnt.nodes.new("ShaderNodeMath")
    p_imp_foam.operation = "MULTIPLY"
    pnt.links.new(p_inv_r.outputs["Result"], p_imp_foam.inputs[0])
    pnt.links.new(p_fnoise.outputs["Fac"], p_imp_foam.inputs[1])

    # Intermittent shoreline foam pockets via stored `shore_dist` attribute.
    p_sattr = pnt.nodes.new("ShaderNodeAttribute")
    p_sattr.attribute_name = "shore_dist"
    p_sband = pnt.nodes.new("ShaderNodeMapRange")
    p_sband.inputs["From Min"].default_value = 0.002
    p_sband.inputs["From Max"].default_value = 0.032
    p_sband.inputs["To Min"].default_value = 0.85
    p_sband.inputs["To Max"].default_value = 0.0
    p_sband.clamp = True
    pnt.links.new(p_sattr.outputs["Fac"], p_sband.inputs["Value"])

    p_sbreak = pnt.nodes.new("ShaderNodeTexNoise")
    p_sbreak.inputs["Scale"].default_value = 10.0
    p_sbreak.inputs["Detail"].default_value = 4.0
    pnt.links.new(p_geom.outputs["Position"], p_sbreak.inputs["Vector"])
    p_smask = pnt.nodes.new("ShaderNodeMapRange")
    p_smask.inputs["From Min"].default_value = 0.56
    p_smask.inputs["From Max"].default_value = 0.74
    p_smask.inputs["To Min"].default_value = 0.0
    p_smask.inputs["To Max"].default_value = 0.80
    p_smask.clamp = True
    pnt.links.new(p_sbreak.outputs["Fac"], p_smask.inputs["Value"])

    p_sfoam = pnt.nodes.new("ShaderNodeMath")
    p_sfoam.operation = "MULTIPLY"
    pnt.links.new(p_sband.outputs["Result"], p_sfoam.inputs[0])
    pnt.links.new(p_smask.outputs["Result"], p_sfoam.inputs[1])

    p_fmax = pnt.nodes.new("ShaderNodeMath")
    p_fmax.operation = "MAXIMUM"
    pnt.links.new(p_imp_foam.outputs["Value"], p_fmax.inputs[0])
    pnt.links.new(p_sfoam.outputs["Value"], p_fmax.inputs[1])

    p_framp = pnt.nodes.new("ShaderNodeValToRGB")
    p_framp.color_ramp.elements[0].position = 0.30
    p_framp.color_ramp.elements[0].color = (0.0, 0.0, 0.0, 1.0)
    p_framp.color_ramp.elements[1].position = 0.62
    p_framp.color_ramp.elements[1].color = (0.90, 0.90, 0.90, 1.0)
    pnt.links.new(p_fmax.outputs["Value"], p_framp.inputs["Fac"])

    p_mix = pnt.nodes.new("ShaderNodeMixShader")
    pnt.links.new(p_framp.outputs["Color"], p_mix.inputs["Fac"])
    pnt.links.new(p_clear.outputs["BSDF"], p_mix.inputs[1])
    pnt.links.new(p_foam.outputs["BSDF"], p_mix.inputs[2])

    # Cycles architectural glass shadow trick: let direct sun shadow rays pass
    # through the refractive water surface so the submerged sandstone bed and
    # scree stones glow warmly in sunlight instead of sitting in black shadow!
    p_lp = pnt.nodes.new("ShaderNodeLightPath")
    p_transp = pnt.nodes.new("ShaderNodeBsdfTransparent")
    p_transp.inputs["Color"].default_value = (0.96, 1.0, 0.98, 1.0)
    p_shmix = pnt.nodes.new("ShaderNodeMixShader")
    pnt.links.new(p_lp.outputs["Is Shadow Ray"], p_shmix.inputs["Fac"])
    pnt.links.new(p_mix.outputs["Shader"], p_shmix.inputs[1])
    pnt.links.new(p_transp.outputs["BSDF"], p_shmix.inputs[2])
    pnt.links.new(p_shmix.outputs["Shader"], p_out.inputs["Surface"])

    # Physical Volume Absorption + subtle emerald-teal mineral Volume Scatter
    # (so red sandstone beds glow luminous emerald-teal in deeper water while
    # shallow cobbles remain crisp and readable).
    p_abs = pnt.nodes.new("ShaderNodeVolumeAbsorption")
    p_abs.inputs["Color"].default_value = (0.10, 0.86, 0.76, 1.0)
    p_abs.inputs["Density"].default_value = 1.25
    p_scat = pnt.nodes.new("ShaderNodeVolumeScatter")
    p_scat.inputs["Color"].default_value = (0.14, 0.62, 0.54, 1.0)
    p_scat.inputs["Density"].default_value = 0.55
    p_scat.inputs["Anisotropy"].default_value = 0.35
    p_vadd = pnt.nodes.new("ShaderNodeAddShader")
    pnt.links.new(p_abs.outputs["Volume"], p_vadd.inputs[0])
    pnt.links.new(p_scat.outputs["Volume"], p_vadd.inputs[1])
    pnt.links.new(p_vadd.outputs["Shader"], p_out.inputs["Volume"])

    pond.data.materials.append(mat)
    return pond


def scatter_grounded_rocks(
    gltf_path: Path,
    rock_mat,
    specs: list[tuple[str, tuple[float, float, float], tuple[float, float, float]]],
    *,
    seed: int = 42,
):
    """Imports a photogrammetry glTF rock once and instances grounded, randomly
    tilted boulders/scree stones (sharing mesh data for minimal memory)."""
    if not gltf_path.exists():
        return []
    before = set(bpy.data.objects)
    bpy.ops.import_scene.gltf(filepath=str(gltf_path))
    proto_objs = [o for o in bpy.data.objects if o not in before and o.type == "MESH"]
    if not proto_objs:
        return []
    proto_mesh = proto_objs[0].data
    if rock_mat is not None:
        proto_mesh.materials.clear()
        proto_mesh.materials.append(rock_mat)
    for o in proto_objs:
        bpy.data.objects.remove(o, do_unlink=True)

    rng = random.Random(seed)
    placed = []
    for name, loc, scale in specs:
        obj = bpy.data.objects.new(name, proto_mesh)
        bpy.context.collection.objects.link(obj)
        obj.location = loc
        obj.scale = scale
        obj.rotation_euler = (
            rng.uniform(-0.28, 0.28),
            rng.uniform(-0.28, 0.28),
            rng.uniform(0.0, math.tau),
        )
        placed.append(obj)
    return placed


def scatter_pond_bed_cobbles(
    gltf_path: Path,
    rock_mat,
    terrain_obj,
    pool_center: tuple[float, float],
    inner_radius: float,
    outer_radius: float,
    *,
    count: int = 120,
    seed: int = 99,
):
    """Raycast-seats a power-law scatter of submerged & shoreline cobbles onto
    the evaluated displaced terrain_obj bed (sharing one mesh datablock)."""
    if not gltf_path.exists() or terrain_obj is None:
        return []
    before = set(bpy.data.objects)
    bpy.ops.import_scene.gltf(filepath=str(gltf_path))
    proto_objs = [o for o in bpy.data.objects if o not in before and o.type == "MESH"]
    if not proto_objs:
        return []
    proto_mesh = proto_objs[0].data
    if rock_mat is not None:
        proto_mesh.materials.clear()
        proto_mesh.materials.append(rock_mat)
    for o in proto_objs:
        bpy.data.objects.remove(o, do_unlink=True)

    depsgraph = bpy.context.evaluated_depsgraph_get()
    eval_terrain = terrain_obj.evaluated_get(depsgraph)
    inv_mat = eval_terrain.matrix_world.inverted()

    rng = random.Random(seed)
    placed = []
    for idx in range(count):
        # Bias distribution toward shallow shoreline shelves.
        u = rng.random()
        r = inner_radius + (outer_radius - inner_radius) * (u ** 0.65)
        ang = rng.uniform(-math.pi, math.pi)
        wx = pool_center[0] + r * math.cos(ang)
        wy = pool_center[1] + r * math.sin(ang)
        if wx < 1.05:
            continue
        origin_local = inv_mat @ bpy.mathutils.Vector((wx, wy, 3.0)) if hasattr(bpy, "mathutils") else None
        from mathutils import Vector
        origin_local = inv_mat @ Vector((wx, wy, 3.0))
        hit, loc_local, _, _ = eval_terrain.ray_cast(origin_local, Vector((0.0, 0.0, -1.0)))
        if not hit:
            continue
        world_hit = eval_terrain.matrix_world @ loc_local
        # Power-law cobble sizing: mostly small 3-10 cm pebbles, a few 18 cm rocks.
        s = 0.008 + 0.032 * (rng.random() ** 2.6)
        obj = bpy.data.objects.new(f"PondCobble_{idx:03d}", proto_mesh)
        bpy.context.collection.objects.link(obj)
        obj.location = (world_hit.x, world_hit.y, world_hit.z + s * 0.4)
        obj.scale = (s * rng.uniform(0.8, 1.3), s * rng.uniform(0.8, 1.3), s * rng.uniform(0.55, 0.9))
        obj.rotation_euler = (
            rng.uniform(-0.35, 0.35),
            rng.uniform(-0.35, 0.35),
            rng.uniform(0.0, math.tau),
        )
        placed.append(obj)
    return placed
