#include <gmsh.h>
#include <iostream>

int main(int argc, char **argv) {
  gmsh::initialize();
  gmsh::model::add("convection_domain");

  double Lx = 2.0;  // Ширина
  double Ly = 1.0;  // Высота
  double lc = 0.025; // Размер ячейки

    // Точки
  int p1 = gmsh::model::geo::addPoint(0, 0, 0, lc);
  int p2 = gmsh::model::geo::addPoint(Lx, 0, 0, lc);
  int p3 = gmsh::model::geo::addPoint(Lx, Ly, 0, lc);
  int p4 = gmsh::model::geo::addPoint(0, Ly, 0, lc);

    // Линии
  int l1 = gmsh::model::geo::addLine(p1, p2); // Низ
  int l2 = gmsh::model::geo::addLine(p2, p3); // Право
  int l3 = gmsh::model::geo::addLine(p3, p4); // Верх
  int l4 = gmsh::model::geo::addLine(p4, p1); // Лево

    // Поверхность
  int cl = gmsh::model::geo::addCurveLoop({l1, l2, l3, l4});
  int s = gmsh::model::geo::addPlaneSurface({cl});

  gmsh::model::geo::synchronize();

  gmsh::model::addPhysicalGroup(1, {l1}, 1, "Bottom");
  gmsh::model::addPhysicalGroup(1, {l2}, 2, "Right");
  gmsh::model::addPhysicalGroup(1, {l3}, 3, "Top");
  gmsh::model::addPhysicalGroup(1, {l4}, 4, "Left");
  gmsh::model::addPhysicalGroup(2, {s}, 5, "Fluid");

  gmsh::model::mesh::generate(2);
  gmsh::write("mesh.msh");

  gmsh::finalize();
  std::cout << "Сетка успешно сгенерирована: mesh.msh\n";
  return 0;
}