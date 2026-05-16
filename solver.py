from dolfin import *
# Отключаем лишний спам в консоль от FEniCS
set_log_level(LogLevel.ERROR)

def run_solver():
    print("1. Загрузка сетки...")
    mesh = Mesh()
    with XDMFFile("domain.xdmf") as infile:
        infile.read(mesh)

    # Загрузка границ (Тот самый тэг "f", который мы задали в конвертере)
    mvc = MeshValueCollection("size_t", mesh, 1)
    with XDMFFile("boundaries.xdmf") as infile:
        infile.read(mvc, "f")
    boundaries = MeshFunction("size_t", mesh, mvc)

    # 2. Физические параметры (Приближение Буссинеска)
    mu = Constant(0.005)    # Вязкость
    rho = Constant(1.0)    # Плотность
    alpha = Constant(0.001) # Температуропроводность
    beta = Constant(10.0)  # Коэффициент теплового расширения (сильнее конвекция)
    g = Constant((0.0, -1.0)) # Гравитация (вниз)
    dt = 0.01
    t_end = 20.0

    # 3. Пространство функций (Элементы Тейлора-Худа: V=2, P=1, T=1)
    # Это математическое требование для стабильности давления в жидкостях
    V_elem = VectorElement("CG", mesh.ufl_cell(), 2) # Скорость
    P_elem = FiniteElement("CG", mesh.ufl_cell(), 1) # Давление
    T_elem = FiniteElement("CG", mesh.ufl_cell(), 1) # Температура
    W = FunctionSpace(mesh, MixedElement([V_elem, P_elem, T_elem]))

    # 4. Граничные условия
    # Тэги из C++: 1=Низ, 2=Право, 3=Верх, 4=Лево
    noslip = Constant((0, 0))
    hot = Constant(1.0)
    cold = Constant(0.0)

    # Прилипание на всех стенках
    bc_u1 = DirichletBC(W.sub(0), noslip, boundaries, 1)
    bc_u2 = DirichletBC(W.sub(0), noslip, boundaries, 2)
    bc_u3 = DirichletBC(W.sub(0), noslip, boundaries, 3)
    bc_u4 = DirichletBC(W.sub(0), noslip, boundaries, 4)

    # Температура: снизу греем, сверху охлаждаем. Слева и справа - теплоизоляция (по умолчанию в МКЭ)
    bc_T_bottom = DirichletBC(W.sub(2), hot, boundaries, 1)
    bc_T_top = DirichletBC(W.sub(2), cold, boundaries, 3)

    bcs = [bc_u1, bc_u2, bc_u3, bc_u4, bc_T_bottom, bc_T_top]

    # 5. Вариационная постановка (Слабая форма)
    w = Function(W)       # Текущее решение: w = (u, p, T)
    w_n = Function(W)     # Решение с прошлого шага (для производной по времени)
    
    u, p, T = split(w)
    u_n, p_n, T_n = split(w_n)
    v, q, s = TestFunctions(W)

    # Формула силы Архимеда (всплытие нагретого)
    buoyancy = rho * beta * T * g

    # Система F = 0 (Неявный метод Эйлера)
    F = (
        # Уравнение импульса (Навье-Стокс)
        rho * inner((u - u_n)/dt, v) * dx
        + rho * inner(dot(u, grad(u)), v) * dx
        + inner(mu * grad(u), grad(v)) * dx
        - inner(p, div(v)) * dx
        - inner(buoyancy, v) * dx
        
        # Уравнение неразрывности (несжимаемость)
        + inner(div(u), q) * dx
        
        # Уравнение энергии (Теплопроводность + перенос)
        + inner((T - T_n)/dt, s) * dx
        + inner(dot(u, grad(T)), s) * dx
        + inner(alpha * grad(T), grad(s)) * dx
    )

    # 6. Подготовка файлов для ParaView (.pvd)
    file_u = File("results/velocity.pvd")
    file_p = File("results/pressure.pvd")
    file_T = File("results/temperature.pvd")

    # 7. Временной цикл
    t = 0.0

    perturbation = Expression("0.5 + 0.1*sin(3.14*x[0])", degree=1)
    w_n.interpolate(Expression(("0", "0", "0", "0.5 * (1.0 - x[1]) + 0.1*sin(3.14*x[0])"), degree=1))

    print("Начинаем расчет...")
    while t < t_end:
        t += dt
        
        # FEniCS сам считает Якобиан и применяет метод Ньютона для решения нелинейной системы F=0
        solve(F == 0, w, bcs, solver_parameters={
            "newton_solver": {
                "relative_tolerance": 1e-4,     # Чуть ослабим точность ради стабильности
                "maximum_iterations": 40,       # Дадим больше шансов сойтись
                "relaxation_parameter": 0.8,    # ВАЖНО: шаг обновления будет на 20% короче (защита от заноса)
                "report": True
            }
        })
        
        # Сохранение результатов текущего шага
        w_n.assign(w)
        _u, _p, _T = w.split()
        
        _u.rename("Velocity", "u")
        _p.rename("Pressure", "p")
        _T.rename("Temperature", "T")
        
        file_u << (_u, t)
        file_p << (_p, t)
        file_T << (_T, t)
        
        print(f"Время: {t:.2f} / {t_end}")

if __name__ == "__main__":
    run_solver()