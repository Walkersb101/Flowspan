"""Headless Blender script: builds the Flowspan cliff waterfall scene, exports
cliff.obj, runs flowspan_waterfall, imports the baked water/spray/volumetric
mist caches, saves waterfall.blend, and renders a PNG screenshot."""

import math
import os
import subprocess
import sys
from pathlib import Path
import bpy
import bmesh

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "blender"))
import flowspan_addon
from flowspan_addon import materials as fs_materials  # noqa: E402


def build_cliff_mesh(name: str = "CliffFace") -> bpy.types.Object:
    """Builds a sculpted cliff face with an upper river ledge, vertical cliff
    drop, plunge-pool basin, and outflow river channel (in Flowspan Y-up coords
    rotated into Blender Z-up)."""
    # Flowspan world box: X in [0, 2.4] m, Y in [0, 1.4] m (up), Z in [0, 0.8] m.
    # In Blender (Z-up), we map Flowspan (X, Y, Z) -> Blender (X, -Z, Y) via
    # the addon's +90 deg X rotation, so here we construct directly in Blender
    # Z-up: X in [0, 2.4], Y in [-0.8, 0.0], Z (height) in [0, 1.4].
    mesh = bpy.data.meshes.new(name)
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(obj)

    bm = bmesh.new()
    # Profile of the cliff + plunge pool + outflow river along X:
    # 0.00 -> 0.85: upper plateau/river bed (Z = 0.92 sloping gently to 0.86)
    # 0.85 -> 0.95: cliff lip & steep rocky drop down to Z = 0.08
    # 0.95 -> 1.55: plunge pool basin (Z = 0.08)
    # 1.55 -> 2.40: outflow river channel (Z = 0.08 sloping to 0.04)
    profile = [
        (0.00, 0.94),
        (0.40, 0.90),
        (0.80, 0.86),
        (0.86, 0.82),
        (0.90, 0.55),
        (0.96, 0.25),
        (1.02, 0.08),
        (1.55, 0.08),
        (2.40, 0.04),
    ]
    # Asymmetric notched cliff profile spanning the widened 1.44 m basin
    # (Blender Y in [-1.20, +0.40], matching Flowspan Z in [-0.32, +1.12]).
    # Includes an asymmetric diagonal lip setback and a mid-fall stepped rock
    # ledge on the right side so the water tumbles & braids organically!
    y_slices = 18
    y_min, y_max = -1.20, 0.40

    top_grid = []
    bot_grid = []
    for xi, (x, z_base) in enumerate(profile):
        row_t = []
        row_b = []
        for yi in range(y_slices + 1):
            t = yi / y_slices
            y = y_min + t * (y_max - y_min)
            # Asymmetric lip setback (±5 cm) across the stream width.
            x_shift = 0.0
            if 0.65 <= x <= 1.05:
                x_shift = 0.055 * math.sin(4.2 * (y + 0.40)) + 0.03 * math.cos(8.5 * y)
            # Stepped mid-fall rock shelf on the right side (y in [-0.72, -0.45])
            # so the right stream hits rock mid-fall and turns into whitewater!
            z_shelf = 0.0
            if 0.92 <= x <= 1.12 and -0.72 <= y <= -0.45:
                z_shelf = 0.16 * math.sin(math.pi * (y + 0.72) / 0.27)
            # Natural canyon banks framing the upper river (x < 0.90) while
            # opening wide into the circular plunge pool (x > 1.00).
            if x < 0.92:
                bank_dist = max(0.0, abs(y - (-0.40)) - 0.28)
                bank_lift = 0.55 * min(1.0, bank_dist / 0.25)
            else:
                bank_lift = 0.0
            rock = 0.018 * math.sin(x * 9.0 + y * 8.0) * math.cos(z_base * 6.0)
            z = z_base + z_shelf + bank_lift + (rock if x > 0.15 else 0.0)
            row_t.append(bm.verts.new((x + x_shift, y, z)))
            row_b.append(bm.verts.new((x + x_shift, y, -0.05)))
        top_grid.append(row_t)
        bot_grid.append(row_b)

    nx = len(profile) - 1
    ny = y_slices
    for i in range(nx):
        for j in range(ny):
            bm.faces.new((top_grid[i][j], top_grid[i + 1][j],
                          top_grid[i + 1][j + 1], top_grid[i][j + 1]))
            bm.faces.new((bot_grid[i][j], bot_grid[i][j + 1],
                          bot_grid[i + 1][j + 1], bot_grid[i + 1][j]))
    # Close side walls.
    for i in range(nx):
        bm.faces.new((bot_grid[i][0], bot_grid[i + 1][0],
                      top_grid[i + 1][0], top_grid[i][0]))
        bm.faces.new((top_grid[i][ny], top_grid[i + 1][ny],
                      bot_grid[i + 1][ny], bot_grid[i][ny]))
    for j in range(ny):
        bm.faces.new((bot_grid[0][j], top_grid[0][j],
                      top_grid[0][j + 1], bot_grid[0][j + 1]))
        bm.faces.new((top_grid[nx][j], bot_grid[nx][j],
                      bot_grid[nx][j + 1], top_grid[nx][j + 1]))

    # ONE asymmetric off-center boulder on the cliff lip (matching its rendered
    # photogrammetry replacement closely) + one smaller staggered outcrop,
    # creating a dominant diagonal torrent + secondary braided streams.
    lip_rocks = [
        ((0.78, -0.28, 0.94), (0.075, 0.070, 0.065)),
        ((0.86, -0.56, 0.92), (0.045, 0.042, 0.040)),
    ]
    for (rx, ry, rz), (sx, sy, sz) in lip_rocks:
        ret = bmesh.ops.create_icosphere(bm, subdivisions=2, radius=1.0)
        for v in ret["verts"]:
            # Angular faceted desert rock perturbation.
            ang = math.atan2(v.co.y, v.co.x)
            jag = 1.0 + 0.18 * math.sin(3.0 * ang + v.co.z * 4.0)
            v.co = (rx + v.co.x * sx * jag,
                    ry + v.co.y * sy * jag,
                    rz + v.co.z * sz * jag)

    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    bm.to_mesh(mesh)
    bm.free()

    # Keep CliffFace as a clean, watertight coarse collider (~650 tris) so
    # 320x188x104 SDF initialization stays fast (<1s). Visual cliff detail comes
    # from SurroundingCanyon + Cycles true micro-displacement + real 3D rocks.

    # Reusable world-space wet sandstone shader (waterline darkening + vertical
    # splash wetness behind the waterfall + desert varnish + true displacement).
    mat = fs_materials.build_wet_rock_material(
        "ZionSandstoneCliff",
        REPO_ROOT / "build" / "textures" / "cliff_side",
        water_level_z=0.19,
        impact_center=(1.25, -0.40, 0.19),
    )

    for poly in mesh.polygons:
        poly.use_smooth = True
    obj.data.materials.append(mat)
    return obj


def build_surrounding_canyon(cliff_mat) -> None:
    """Extends the basalt cliff wall, flanking canyon slopes, and rocky valley
    floor far beyond the camera frustum so the scene looks like a real
    landscape photograph rather than a floating block."""
    # Wide flanking cliff wall extending Y in [-8, +8] m behind the waterfall,
    # with high mesh density for stepped basalt ledges and Cycles displacement.
    bpy.ops.mesh.primitive_grid_add(x_subdivisions=96, y_subdivisions=96,
                                    size=1.0, location=(0.0, 0.0, 0.0))
    terrain = bpy.context.active_object
    terrain.name = "SurroundingCanyon"
    mesh = terrain.data
    for v in mesh.vertices:
        # Map u, v in [-0.5, 0.5] to X in [-2.0, 10.0], Y in [-8.0, 7.2].
        x = 4.0 + v.co.x * 12.0
        y = -0.4 + v.co.y * 15.2
        # Natural jagged circular plunge-pool basin centered at (1.55, -0.40)
        # transitioning into a meandering outflow stream, so there is no
        # straight trough or artificial channel edge anywhere.
        dy_center = abs(y - (-0.40))
        in_lip_y = dy_center < 0.34
        dx_pool = x - 1.55
        dy_pool = y - (-0.40)
        r_pool = math.hypot(dx_pool, dy_pool)
        angle = math.atan2(dy_pool, dx_pool)
        # Jagged rocky shoreline radius (~1.15 m + angular rock ledges) with a
        # gentle foreground bank so the camera looks across the full pond.
        shore_r = 1.15 + 0.16 * math.sin(3.0 * angle) + 0.10 * math.cos(5.0 * angle + 0.7)
        in_outlet = (x > 2.35) and (abs(y - (-0.40 + 0.15 * math.sin(x))) < 0.45)

        if x < 0.12:
            # Canyon backdrop rising behind the upstream river bend so no pale
            # sky triangle or flat emitter edge is visible.
            z = 1.65 + 0.35 * min(1.0, dy_center / 2.5)
        elif x < 0.88:
            # Keep riverbed slightly below water surface so only the physics
            # lip rocks break the flow.
            z = 0.80 if in_lip_y else 1.25 + 0.45 * min(1.0, dy_center / 3.0)
        elif x < 1.05:
            t = (x - 0.88) / 0.17
            z_hi = 0.90 if in_lip_y else 1.35 + 0.35 * min(1.0, dy_center / 3.0)
            z_lo = -0.05 if r_pool < shore_r else 0.22 + 0.25 * min(1.0, (r_pool - shore_r) / 0.6)
            z = (1.0 - t) * z_hi + t * z_lo
        else:
            if r_pool < shore_r:
                # Deep rocky plunge-pool bowl.
                frac = r_pool / shore_r
                z = -0.08 + 0.18 * (frac * frac)
            elif in_outlet:
                z = 0.04
            else:
                # Jagged rocky shoreline rising gently around the pond.
                dist_shore = max(0.0, r_pool - shore_r)
                z = 0.16 + 0.18 * min(1.0, dist_shore / 0.80) + 0.06 * max(0.0, dist_shore - 0.80)
        v.co = (x, y, z)
    mesh.update()

    sub = terrain.modifiers.new(name="CanyonSubsurf", type="SUBSURF")
    sub.levels = 2
    sub.render_levels = 3
    tex = bpy.data.textures.new("CanyonRockTex", type="VORONOI")
    tex.noise_scale = 0.35
    disp = terrain.modifiers.new(name="CanyonDisplace", type="DISPLACE")
    disp.texture = tex
    disp.strength = 0.14
    disp.mid_level = 0.5
    for poly in mesh.polygons:
        poly.use_smooth = True
    terrain.data.materials.append(cliff_mat)

    # Reusable optically deep, shoreline-aware canyon pond (clear shallow edges
    # showing submerged rocks, deepening to emerald-teal via Volume Absorption).
    fs_materials.build_natural_water_pond(
        "PlungePoolPond",
        center=(1.85, -0.40, 0.19),
        size=3.2,
        impact_center=(1.25, -0.40, 0.19),
        terrain_obj=terrain,
    )

    # Power-law scatter of grounded photogrammetry sandstone boulders & shallow
    # submerged scree stones (all sharing world-space wet-rock shading!).
    boulder_gltf = REPO_ROOT / "build" / "models" / "boulder_01" / "boulder_01_1k.gltf"
    rock_specs = [
        # Asymmetric cliff-lip rocks closely matching the physics collider.
        ("LipSplitRockA", (0.78, -0.28, 0.93), (0.032, 0.030, 0.026)),
        ("LipSplitRockB", (0.86, -0.56, 0.91), (0.019, 0.018, 0.016)),
        # Overhanging upstream canyon bend boulders framing the river entry so
        # no flat emitter edge is visible at the top of frame.
        ("UpstreamBendL", (0.12, -0.66, 1.02), (0.12, 0.10, 0.08)),
        ("UpstreamBendR", (0.10, -0.14, 1.04), (0.13, 0.11, 0.09)),
        # Asymmetric grounded shoreline boulders (seated into the shallow bed,
        # with tops breaking the water surface for foreground depth).
        ("ShoreBoulderL1", (1.68, -1.06, 0.16), (0.075, 0.065, 0.052)),
        ("ShoreBoulderL2", (1.92, -1.16, 0.14), (0.048, 0.042, 0.035)),
        ("ShoreBoulderL3", (1.38, -1.12, 0.13), (0.038, 0.032, 0.026)),
        ("ShoreBoulderR1", (1.88, 0.24, 0.16), (0.068, 0.058, 0.046)),
        ("ShoreBoulderR2", (1.68, 0.16, 0.13), (0.038, 0.034, 0.026)),
    ]
    fs_materials.scatter_grounded_rocks(boulder_gltf, cliff_mat, rock_specs, seed=42)
    # Raycast-seat 120 power-law submerged & shoreline sandstone cobbles onto
    # the evaluated pond bed with a warm sunlit amber-sandstone cobble material
    # so they read clearly through the emerald water!
    cobble_mat = fs_materials.build_wet_rock_material(
        "ZionPondCobbles",
        REPO_ROOT / "build" / "textures" / "cliff_side",
        water_level_z=0.19,
        impact_center=(1.25, -0.40, 0.19),
        value=0.86,
        wet_darken=0.72,
        disp_scale=0.015,
    )
    fs_materials.scatter_pond_bed_cobbles(
        boulder_gltf, cobble_mat, terrain,
        pool_center=(1.55, -0.40), inner_radius=0.35, outer_radius=1.25,
        count=140, seed=99,
    )


def setup_scene_and_render(blend_out: Path, render_out: Path,
                           cache_dir: Path, binary: Path, frames: int,
                           skip_bake: bool = False,
                           preview: bool = False,
                           hero: bool = False,
                           video: bool = False) -> None:
    bpy.ops.wm.read_factory_settings(use_empty=True)
    flowspan_addon.register()

    cliff = build_cliff_mesh("CliffFace")
    # Use CliffFace as the physics collider OBJ, and render the seamless
    # SurroundingCanyon so there are zero artificial trough walls or seams.
    cliff.hide_render = True
    build_surrounding_canyon(cliff.data.materials[0])

    # Configure Flowspan scene settings.
    s = bpy.context.scene.flowspan
    s.binary_path = str(binary)
    s.cache_dir = str(cache_dir)
    s.collider_object = cliff.name
    s.frames = frames
    s.dt_s = 1.0 / 60.0
    s.wind_x = 1.8

    # Export cliff OBJ (in Flowspan Y-up coordinates) and bake.
    collider_obj_path = cache_dir / "cliff.obj"
    cache_dir.mkdir(parents=True, exist_ok=True)
    bpy.ops.object.select_all(action="DESELECT")
    cliff.select_set(True)
    bpy.context.view_layer.objects.active = cliff
    bpy.ops.wm.obj_export(
        filepath=str(collider_obj_path),
        export_selected_objects=True,
        export_triangulated_mesh=True,
        forward_axis="NEGATIVE_Z",
        up_axis="Y",
    )

    video_start = 96
    if not skip_bake:
        cmd = [
            str(binary),
            "--collider", str(collider_obj_path),
            "--out-dir", str(cache_dir),
            "--preset", "hero" if hero else "fast",
            "--frames", str(frames),
            "--dt", f"{s.dt_s:.6f}",
            "--wind-x", f"{s.wind_x:.3f}",
        ]
        if video:
            cmd += ["--export-start", str(video_start), "--export-stride", "2"]
        subprocess.run(cmd, check=True)

    # Import final baked frame with reusable noise-feathered radial pond handoff
    # so the dynamic FLIP impact core blends organically into the clear pond!
    bpy.ops.flowspan.import_frame(
        frame_index=frames, hero_mode=hero, preview_mode=preview,
        pond_blend_radius=0.52, pond_blend_y=0.22,
        pond_impact_x=1.28, pond_impact_z=0.40,
    )

    # Pulled-back landscape camera (34 mm) framing the sunlit shoreline cobbles,
    # emerald-amber pond, rising mist, and waterfall emerging from canyon bend.
    cam_data = bpy.data.cameras.new("Camera")
    cam_data.lens = 34.0
    cam_obj = bpy.data.objects.new("Camera", cam_data)
    bpy.context.collection.objects.link(cam_obj)
    cam_obj.location = (3.25, -1.52, 0.96)
    direction = (1.18 - cam_obj.location.x, -0.40 - cam_obj.location.y,
                 0.40 - cam_obj.location.z)
    from mathutils import Vector
    cam_obj.rotation_euler = Vector(direction).to_track_quat("-Z", "Y").to_euler()
    bpy.context.scene.camera = cam_obj

    # Bright warm late-afternoon canyon Sun lamp + soft Nishita sky fill so
    # dry Navajo sandstone glows luminous peach-orange while wet rock behind
    # the falls stays deep mahogany.
    sun_data = bpy.data.lights.new(name="CanyonSun", type="SUN")
    sun_data.energy = 4.6
    sun_data.angle = math.radians(1.2)
    sun_data.color = (1.0, 0.94, 0.85)
    sun_obj = bpy.data.objects.new(name="CanyonSun", object_data=sun_data)
    bpy.context.collection.objects.link(sun_obj)
    sun_obj.rotation_euler = (math.radians(46.0), math.radians(12.0), math.radians(132.0))

    world = bpy.data.worlds.new("NishitaSky")
    world.use_nodes = True
    wnt = world.node_tree
    wnt.nodes.clear()
    w_out = wnt.nodes.new("ShaderNodeOutputWorld")
    w_bg = wnt.nodes.new("ShaderNodeBackground")
    w_bg.inputs["Strength"].default_value = 0.11
    w_sky = wnt.nodes.new("ShaderNodeTexSky")
    w_sky.sky_type = "NISHITA"
    w_sky.sun_disc = False
    w_sky.sun_elevation = math.radians(28.0)
    w_sky.sun_rotation = math.radians(140.0)
    w_sky.air_density = 1.2
    w_sky.dust_density = 1.0
    wnt.links.new(w_sky.outputs["Color"], w_bg.inputs["Color"])
    wnt.links.new(w_bg.outputs["Background"], w_out.inputs["Surface"])
    bpy.context.scene.world = world

    # Render with Cycles CPU + multiple volume bounces (bright white mist) +
    # OpenImageDenoise + AgX Medium High Contrast (+0.75 EV sunlit exposure).
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.volume_bounces = 4
    scene.cycles.max_bounces = 8
    scene.cycles.transmission_bounces = 10
    scene.cycles.samples = 16 if preview else 96
    scene.cycles.use_denoising = True
    scene.cycles.denoiser = "OPENIMAGEDENOISE"
    scene.view_settings.view_transform = "AgX"
    scene.view_settings.look = "AgX - Medium High Contrast"
    scene.view_settings.exposure = 0.75
    scene.render.resolution_x = 640 if preview else 1280
    scene.render.resolution_y = 360 if preview else 720
    scene.render.filepath = str(render_out)

    if video:
        # Render steady-state 3-second MP4 (frames 96..240 @ stride 2 -> 73
        # frames at 24 fps) directly via Blender's built-in FFmpeg H.264.
        n_vid_frames = (frames - video_start) // 2 + 1
        s.sequence_enabled = True
        s.sequence_start_sim_frame = video_start
        s.sequence_stride = 2
        s.sequence_hero_mode = hero
        s.sequence_preview_mode = preview
        scene.frame_start = 1
        scene.frame_end = n_vid_frames
        scene.render.fps = 24
        scene.render.image_settings.file_format = "FFMPEG"
        scene.render.ffmpeg.format = "MPEG4"
        scene.render.ffmpeg.codec = "H264"
        scene.render.ffmpeg.constant_rate_factor = "HIGH"
        scene.render.filepath = str(render_out)
        bpy.ops.wm.save_as_mainfile(filepath=str(blend_out))
        bpy.ops.render.render(animation=True)
    else:
        bpy.ops.wm.save_as_mainfile(filepath=str(blend_out))
        bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    skip_bake = "--skip-bake" in argv
    preview = "--preview" in argv
    hero = "--hero" in argv
    video = "--video" in argv
    cache = REPO_ROOT / "build" / ("blender_waterfall_hero_cache" if hero else "blender_waterfall_cache")
    binary = REPO_ROOT / "build" / "headless-release" / "flowspan_waterfall"
    blend = REPO_ROOT / "build" / "waterfall.blend"
    if video:
        render = REPO_ROOT / "build" / ("blender_waterfall_preview.mp4" if preview else "blender_waterfall_render.mp4")
    else:
        render = REPO_ROOT / "build" / ("blender_waterfall_preview.png" if preview else "blender_waterfall_render.png")
    sim_frames = 240 if video else 120
    setup_scene_and_render(blend, render, cache, binary, frames=sim_frames,
                           skip_bake=skip_bake, preview=preview, hero=hero,
                           video=video)
