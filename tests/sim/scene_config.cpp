#include "sim/scene_config.hpp"

#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "sim/export.hpp"

TEST_CASE("SceneConfig presets validate and serialize cleanly", "[sim]") {
  const auto dam = sim::SceneConfig::default_dam_break();
  CHECK_NOTHROW(dam.validate());
  CHECK(dam.fluid_domains.size() == 1);
  CHECK(dam.to_summary_text().find("name=dam_break") != std::string::npos);

  const auto wf = sim::SceneConfig::wind_waterfall();
  CHECK_NOTHROW(wf.validate());
  CHECK(wf.fluid_domains.size() == 2);
  CHECK(wf.air_domains.size() == 1);
  CHECK(wf.air_domains[0].nested_regions.size() == 1);
  CHECK(wf.sources.size() == 1);
  CHECK(wf.sinks.size() == 1);

  auto bad = dam;
  bad.frame_dt_s = 0.0f;
  CHECK_THROWS_AS(bad.validate(), std::invalid_argument);
}

TEST_CASE("write_particles_ply and write_mesh_obj produce valid Blender files",
          "[sim]") {
  const auto tmp_dir =
      std::filesystem::temp_directory_path() / "flowspan_export_test";
  const auto ply_path = tmp_dir / "particles.ply";
  const auto obj_path = tmp_dir / "surface.obj";

  sim::Particles p;
  p.resize(2);
  p.x = {0.1f, 0.4f};
  p.y = {0.2f, 0.5f};
  p.z = {0.3f, 0.6f};
  p.vx = {1.0f, 0.0f};
  p.vy = {-2.0f, 0.0f};
  p.vz = {0.5f, 0.0f};
  sim::write_particles_ply(ply_path, p);

  {
    std::ifstream in(ply_path);
    std::ostringstream buf;
    buf << in.rdbuf();
    const std::string text = buf.str();
    CHECK(text.find("element vertex 2") != std::string::npos);
    CHECK(text.find("property float vx") != std::string::npos);
    CHECK(text.find("0.1 0.2 0.3 1 -2 0.5") != std::string::npos);
  }

  sim::SurfaceMesh mesh;
  mesh.vertices = {{0.0f, 0.0f, 0.0f}, {1.0f, 0.0f, 0.0f}, {0.0f, 1.0f, 0.0f}};
  mesh.triangles = {{0, 1, 2}};
  sim::write_mesh_obj(obj_path, mesh);

  {
    std::ifstream in(obj_path);
    std::ostringstream buf;
    buf << in.rdbuf();
    const std::string text = buf.str();
    CHECK(text.find("v 1 0 0") != std::string::npos);
    CHECK(text.find("f 1 2 3") != std::string::npos);
  }

  mesh.triangles.push_back({0, 1, 99});
  CHECK_THROWS_AS(sim::write_mesh_obj(obj_path, mesh), std::out_of_range);

  std::filesystem::remove_all(tmp_dir);
}
