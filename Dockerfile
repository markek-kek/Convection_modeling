# ИСПОЛЬЗУЕМ ОБРАЗ С ПОДДЕРЖКОЙ ARM64 (M1/M2/M3)
FROM condaforge/miniforge3:latest

# Отключаем интерактивные диалоги apt
ENV DEBIAN_FRONTEND=noninteractive

USER root

# Ставим базовую системную библиотеку OpenGL, которая заменила устаревший mesa-glx
RUN apt-get update && apt-get install -y --no-install-recommends \
    libgl1 \
    && apt-get clean && rm -rf /var/lib/apt/lists/*

# Создаем пользователя для безопасности
RUN useradd -m fenicsuser
WORKDIR /home/fenicsuser/project

# Устанавливаем FEniCS нативно под ARM64 + meshio и h5py через Mamba.
# Добавляем openmpi явно, чтобы убедиться в корректной работе mpirun.
RUN mamba install -y -c conda-forge \
    python=3.10 \
    fenics \
    meshio \
    h5py \
    openmpi \
    && mamba clean --all -f -y

# Копируем скрипт и файлы сетки из текущей папки хоста в контейнер
COPY solver_mpi.py ./
COPY *.xdmf ./
COPY *.h5 ./

# Создаем папку для вывода результатов и настраиваем права доступа
RUN mkdir -p results && chown -R fenicsuser:fenicsuser /home/fenicsuser

USER fenicsuser

# Запускаем вычисления на 4 ядрах твоего Mac M1
CMD ["mpirun", "-n", "4", "python3", "solver_mpi.py"]