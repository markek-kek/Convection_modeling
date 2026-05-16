from dolfin import *
import time

# Отключаем лишний спам от всех ядер
set_log_level(LogLevel.ERROR)

# Функция, чтобы в консоль писал только главный процесс 
def print_0(msg):
    if MPI.comm_world.rank == 0:
        print(msg)

def run_solver():
    print_0("1. Загрузка сетки...")
    mesh = Mesh()
    with XDMFFile(MPI.comm_world, "domain.xdmf") as infile:
        infile.read(mesh)

    mvc = MeshValueCollection("size_t", mesh, 1)
    with XDMFFile(MPI.comm_world, "boundaries.xdmf") as infile:
        infile.read(mvc, "f")
    boundaries = MeshFunction("size_t", mesh, mvc)

    # 2. Физические параметры
    mu = Constant(0.005)    
    rho = Constant(1.0)    
    alpha = Constant(0.001) 
    beta = Constant(25.0)  
    g = Constant((0.0, -1.0)) 
    
    dt = 0.001
    dt_const = Constant(dt) # Обернули в Constant для динамического изменения в формуле без перекомпиляции
    t_end = 10.0

    # 3. Пространство функций
    V_elem = VectorElement("CG", mesh.ufl_cell(), 2)
    P_elem = FiniteElement("CG", mesh.ufl_cell(), 1)
    T_elem = FiniteElement("CG", mesh.ufl_cell(), 1)
    W = FunctionSpace(mesh, MixedElement([V_elem, P_elem, T_elem]))

    # 4. Граничные условия
    noslip = Constant((0, 0))
    hot = Constant(1.0)
    cold = Constant(0.0)

    bc_u1 = DirichletBC(W.sub(0), noslip, boundaries, 1)
    bc_u2 = DirichletBC(W.sub(0), noslip, boundaries, 2)
    bc_u3 = DirichletBC(W.sub(0), noslip, boundaries, 3)
    bc_u4 = DirichletBC(W.sub(0), noslip, boundaries, 4)
    bc_T_bottom = DirichletBC(W.sub(2), hot, boundaries, 1)
    bc_T_top = DirichletBC(W.sub(2), cold, boundaries, 3)
    bcs = [bc_u1, bc_u2, bc_u3, bc_u4, bc_T_bottom, bc_T_top]

    # 5. Вариационная постановка
    w = Function(W)
    w_n = Function(W)
    
    # 6. Синусоидальная раскачка для создания шума
    w_n.interpolate(Expression(("0", "0", "0", "0.5 * (1.0 - x[1]) + 0.05*sin(3.14*x[0])"), degree=1))

    u, p, T = split(w)
    u_n, p_n, T_n = split(w_n)
    v, q, s = TestFunctions(W)

    buoyancy = rho * beta * T * g
    h = CellDiameter(mesh)
    u_mag = sqrt(dot(u, u) + 1e-6)
    tau = h / (2.0 * u_mag + 1e-6)

    F = (
        rho * inner((u - u_n)/dt_const, v) * dx
        + rho * inner(dot(u, grad(u)), v) * dx
        + inner(mu * grad(u), grad(v)) * dx
        - inner(p, div(v)) * dx
        - inner(buoyancy, v) * dx
        + inner(div(u), q) * dx
        + inner((T - T_n)/dt_const, s) * dx
        + inner(dot(u, grad(T)), s) * dx
        + inner(alpha * grad(T), grad(s)) * dx
        + tau * inner(dot(u, grad(u)), dot(u, grad(v))) * dx
    )

    # 7. Файлы сохранения
    file_u = File("results/velocity.pvd")
    file_p = File("results/pressure.pvd")
    file_T = File("results/temperature.pvd")

    t = 0.0
    step = 0
    print_0(f"{'Step':<6} | {'Sim Time':<10} | {'Current Beta':<12} | {'dt':<10} | {'Time/step':<10}")
    print_0("-" * 68)

    # НАСТРОЙКИ СУПЕР-СОЛВЕРА (MUMPS + Релаксация)
    solver_params = {
        "newton_solver": {
            "linear_solver": "mumps",      # Параллельный прямой решатель
            "relative_tolerance": 1e-4,    # Ослабленная точность для стабильности
            "maximum_iterations": 70,      # Даем больше попыток
            "relaxation_parameter": 0.5,   # Плавный шаг (чтобы не улететь в бесконечность)
            "error_on_nonconvergence": False,
            "report": False
        }
    }
    ramp_up_time = 4.0
    beta_final = 50.0
    beta_start = 5.0

    while t < t_end:
        
        # Адаптивный шаг по времени на основе максимальной скорости
        _u_prev, _, _ = w_n.split(deepcopy=True)
        v_max = _u_prev.vector().norm("linf")  # Ищем максимальную скорость в домене по модулю
        
        # Настройки адаптивного шага
        cfl_target = 0.007  # Параметр подгонки: если все равно падает на вихрях, уменьши до 0.015
        dt_max = 0.005      # Максимальный шаг (когда всё спокойно и "летает")
        dt_min = 1e-6     # Защита, чтобы расчет не завис намертво
        
        if v_max > 5e-5:
            dt_new = cfl_target / v_max
        else:
            dt_new = dt_max
            
        # Ограничиваем dt в заданных рамках
        dt = min(max(dt_new, dt_min), dt_max)
        dt_const.assign(dt)  # Передаем новый шаг внутрь уравнений FEniCS
        
        t += dt
        step += 1
        
        # Плавный расчет текущего значения beta
        if t < ramp_up_time:
            # Линейно растем от beta_start до beta_final
            new_beta = beta_start + (beta_final - beta_start) * (t / ramp_up_time)
            beta.assign(new_beta)
        else:
            beta.assign(beta_final)

        start_time = time.time()
        
        # Решаем систему
        solve(F == 0, w, bcs, solver_parameters=solver_params)
        
        compute_time = time.time() - start_time
        
        # Обновляем решение
        w_n.assign(w)
        
        # Логируем с учетом текущей мощности конвекции и шага dt
        print_0(f"{step:<6} | {t:<10.3f} | {float(beta):<12.2f} | {dt:<10.5f} | {compute_time:<10.2f}")

        # Запись каждые 10 шагов
        if step % 10 == 0:
            _u, _p, _T = w.split(deepcopy=True) # deepcopy для защиты от битых файлов
            _u.rename("Velocity", "u")
            _T.rename("Temperature", "T")
            file_u << (_u, t)
            file_T << (_T, t)

if __name__ == "__main__":
    run_solver()