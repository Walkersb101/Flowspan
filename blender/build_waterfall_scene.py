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
import flowspan_addon  # noqa: E402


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
    y_slices = 12
    y_min, y_max = -0.80, 0.00

    # Create top surface grid with carved river channel in the center (Y ~ -0.4)
    # and higher rocky banks on the sides.
    top_grid = []
    for xi, (x, z_base) in enumerate(profile):
        row = []
        for yi in range(y_slices + 1):
            t = yi / y_slices
            y = y_min + t * (y_max - y_min)
            # Channel walls rise on the left/right edges (|t - 0.5| > 0.30).
            bank = max(0.0, abs(t - 0.5) - 0.26) * 0.75
            # Subtle deterministic rock roughness on the cliff face.
            rock = 0.015 * math.sin(x * 11.0 + y * 9.0) * math.cos(z_base * 7.0)
            z = z_base + bank + rock
            row.append(bm.verts.new((x, y, z)))
        top_grid.append(row)

    # Bottom base at Z = -0.05 to make a watertight solid cliff block.
    bot_grid = []
    for xi, (x, _) in enumerate(profile):
        row = []
        for yi in range(y_slices + 1):
            t = yi / y_slices
            y = y_min + t * (y_max - y_min)
            row.append(bm.verts.new((x, y, -0.05)))
        bot_grid.append(row)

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

    bmesh.ops.recalc_face_normals(bm, faces=bm.faces)
    bm.to_mesh(mesh)
    bm.free()

    # Dark wet mossy basalt rock material.
    mat = bpy.data.materials.new("BasaltCliff")
    mat.use_nodes = True
    bsdf = mat.node_tree.nodes.get("Principled BSDF")
    if bsdf:
        bsdf.inputs["Base Color"].default_value = (0.09, 0.11, 0.08, 1.0)
        bsdf.inputs["Roughness"].default_value = 0.65
    obj.data.materials.append(mat)
    return obj


def setup_scene_and_render(blend_out: Path, render_out: Path,
                           cache_dir: Path, binary: Path, frames: int) -> None:
    bpy.ops.wm.read_factory_settings(use_empty=True)
    flowspan_addon.register()

    cliff = build_cliff_mesh("CliffFace")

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

    subprocess.run([
        str(binary),
        "--collider", str(collider_obj_path),
        "--out-dir", str(cache_dir),
        "--frames", str(frames),
        "--dt", f"{s.dt_s:.6f}",
        "--wind-x", f"{s.wind_x:.3f}",
    ], check=True)

    # Import final baked frame (water surface + spray + volumetric mist).
    bpy.ops.flowspan.import_frame(frame_index=frames)

    # Camera framed on the cliff waterfall, plunge pool, and mist plume.
    cam_data = bpy.data.cameras.new("Camera")
    cam_obj = bpy.data.objects.new("Camera", cam_data)
    bpy.context.collection.objects.link(cam_obj)
    cam_obj.location = (3.15, -2.85, 1.35)
    direction = (1.20 - cam_obj.location.x, -0.40 - cam_obj.location.y,
                 0.45 - cam_obj.location.z)
    rot_quat = bpy.mathutils.Vector(direction).to_track_quat("-Z", "Y") if hasattr(bpy, "mathutils") else None
    if rot_quat is None:
        from mathutils import Vector
        rot_quat = Vector(direction).to_track_quat("-Z", "Y")
    cam_obj.rotation_euler = rot_quat.to_euler()
    bpy.context.scene.camera = cam_obj

    # Sun + sky world lighting.
    sun_data = bpy.data.lights.new("Sun", type="SUN")
    sun_data.energy = 3.5
    sun_obj = bpy.data.objects.new("Sun", sun_data)
    bpy.context.collection.objects.link(sun_obj)
    sun_obj.rotation_euler = (math.radians(45), math.radians(15), math.radians(-30))

    world = bpy.data.worlds.new("Sky")
    world.use_nodes = True
    bg = world.node_tree.nodes.get("Background")
    if bg:
        bg.inputs["Color"].default_value = (0.45, 0.56, 0.68, 1.0)
        bg.inputs["Strength"].default_value = 0.9
    bpy.context.scene.world = world

    # Render with Cycles CPU (reliable headless without GPU/EGL).
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.device = "CPU"
    scene.cycles.samples = 24
    scene.cycles.use_denoising = False
    scene.render.resolution_x = 960
    scene.render.resolution_y = 600
    scene.render.filepath = str(render_out)

    bpy.ops.wm.save_as_mainfile(filepath=str(blend_out))
    bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    cache = REPO_ROOT / "build" / "blender_waterfall_cache"
    binary = REPO_ROOT / "build" / "headless-release" / "flowspan_waterfall"
    blend = REPO_ROOT / "build" / "waterfall.blend"
    render = REPO_ROOT / "build" / "blender_waterfall_render.png"
    setup_scene_and_render(blend, render, cache, binary, frames=120)
