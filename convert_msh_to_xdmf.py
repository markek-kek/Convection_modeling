import meshio
import numpy as np

def create_xdmf():
    print("Чтение mesh.msh...")
    msh = meshio.read("mesh.msh")

    # 1. Делаем честный 2D (убираем Z)
    points = msh.points[:, :2]

    # 2. Обработка треугольников (Домен)
    triangle_cells = None
    triangle_data = None

    for cell_block in msh.cells:
        if cell_block.type == "triangle":
            triangle_cells = cell_block.data
            # Ищем данные конкретно для этого блока треугольников
            if "gmsh:physical" in msh.cell_data_dict:
                triangle_data = msh.cell_data_dict["gmsh:physical"]["triangle"]
            break

    if triangle_cells is not None:
        # Сохраняем сетку домена
        # Если данных нет, создаем массив из нулей (тэг по умолчанию)
        if triangle_data is None:
            triangle_data = np.zeros(len(triangle_cells), dtype=np.int32)
            
        domain_mesh = meshio.Mesh(
            points=points,
            cells=[("triangle", triangle_cells)],
            cell_data={"f": [triangle_data]}
        )
        domain_mesh.write("domain.xdmf")
        print("Сохранено: domain.xdmf")

    # 3. Обработка линий (Границы)
    line_cells = None
    line_data = None

    for cell_block in msh.cells:
        if cell_block.type == "line":
            line_cells = cell_block.data
            # Вот тут была ошибка. Берем данные именно для линий.
            if "gmsh:physical" in msh.cell_data_dict:
                all_line_data = msh.cell_data_dict["gmsh:physical"]["line"]
                # Обрезаем данные, если их больше, чем линий (или берем нужную часть)
                line_data = all_line_data[:len(line_cells)]
            break

    if line_cells is not None:
        if line_data is None:
            line_data = np.zeros(len(line_cells), dtype=np.int32)

        boundary_mesh = meshio.Mesh(
            points=points,
            cells=[("line", line_cells)],
            cell_data={"f": [line_data]}
        )
        boundary_mesh.write("boundaries.xdmf")
        print("Сохранено: boundaries.xdmf")

if __name__ == "__main__":
    create_xdmf()