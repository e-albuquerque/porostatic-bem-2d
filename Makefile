# ==============================================================================
# Makefile multiplataforma para compilacao automatica do POROSTATIC (Fortran 2008)
# Suporta automaticamente: Windows (MSYS2/MinGW), Google Colab, Linux e macOS
# ==============================================================================

SRC      := porostatic.f90
OBJ      := porostatic.o
MODS     := poro_kinds_mod.mod poro_types_mod.mod \
            poro_solver_mod.mod poro_bem_mod.mod poro_io_mod.mod

FC       := gfortran
FFLAGS   := -O3 -fopenmp -Wall -Wextra -std=f2008
LDFLAGS  := -fopenmp
EMPTY    :=

# ------------------------------------------------------------------------------
# Deteccao automatica do Sistema Operacional / Ambiente
# ------------------------------------------------------------------------------
IS_WINDOWS := $(or $(filter Windows_NT,$(OS)),$(findstring mingw,$(MAKE_HOST)),$(findstring windows,$(MAKE_HOST)))

ifneq ($(IS_WINDOWS),)
    DETECTED_OS := Windows
    SHELL       := cmd.exe
    ifneq ($(wildcard C:/msys64/ucrt64/bin/gfortran.exe),)
        export PATH := C:\msys64\ucrt64\bin;$(PATH)
    endif
    EXE_EXT     := .exe
    LIBS        := -llapack -lblas
    RUN_PREFIX  := .\$(EMPTY)
else
    UNAME_S := $(shell uname -s)
    COLAB_CHECK := $(or $(COLAB_RELEASE_TAG),$(COLAB_GPU),$(COLAB_JUPYTER_IP),$(wildcard /usr/colab),$(wildcard /content/sample_data))

    ifneq ($(COLAB_CHECK),)
        DETECTED_OS := Google_Colab
    else ifeq ($(UNAME_S),Linux)
        DETECTED_OS := Linux
    else
        DETECTED_OS := $(UNAME_S)
    endif

    EXE_EXT    :=
    RUN_PREFIX := ./

    # Selecao automatica de LAPACK/BLAS em Linux / Google Colab / macOS
    ifeq ($(UNAME_S),Darwin)
        LIBS := -framework Accelerate
    else ifneq ($(wildcard /usr/lib/x86_64-linux-gnu/liblapack.so /usr/lib/aarch64-linux-gnu/liblapack.so /usr/lib64/liblapack.so /usr/lib/liblapack.so),)
        LIBS := -llapack -lblas
    else ifneq ($(wildcard /usr/lib/x86_64-linux-gnu/libopenblas.so /usr/lib/aarch64-linux-gnu/libopenblas.so /usr/lib64/libopenblas.so /usr/lib/libopenblas.so),)
        LIBS := -lopenblas
    else
        LIBS := -llapack -lblas
    endif
endif

TARGET := porostatic$(EXE_EXT)

.PHONY: all check-env run clean info

all: check-env $(TARGET)

# No Google Colab, instala automaticamente gfortran/LAPACK caso nao estejam presentes
check-env:
ifeq ($(DETECTED_OS),Google_Colab)
	@command -v $(FC) >/dev/null 2>&1 || (echo "[Colab] Instalando gfortran..." && apt-get update -qq && apt-get install -y -qq gfortran)
	@ld -llapack -lblas --verbose >/dev/null 2>&1 || ld -lopenblas --verbose >/dev/null 2>&1 || \
		(echo "[Colab] Instalando liblapack-dev e libblas-dev..." && apt-get update -qq && apt-get install -y -qq liblapack-dev libblas-dev)
endif

$(TARGET): $(OBJ)
ifeq ($(DETECTED_OS),Windows)
	@echo [Makefile] Ambiente detectado: $(DETECTED_OS) ^| Linkando $(TARGET)...
else
	@echo "[Makefile] Ambiente detectado: $(DETECTED_OS) | Linkando $(TARGET)..."
endif
	$(FC) $(LDFLAGS) -o $(TARGET) $(OBJ) $(LIBS)

%.o: %.f90
ifeq ($(DETECTED_OS),Windows)
	@echo [Makefile] Ambiente detectado: $(DETECTED_OS) ^| Compilando $<...
else
	@echo "[Makefile] Ambiente detectado: $(DETECTED_OS) | Compilando $<..."
endif
	$(FC) $(FFLAGS) -c $< -o $@

run: all
	$(RUN_PREFIX)$(TARGET)

info:
ifeq ($(DETECTED_OS),Windows)
	@echo Sistema detectado : $(DETECTED_OS)
	@echo Compilador        : $(FC)
	@echo Flags             : $(FFLAGS)
	@echo Bibliotecas       : $(LIBS)
	@echo Executavel        : $(TARGET)
else
	@echo "Sistema detectado : $(DETECTED_OS)"
	@echo "Compilador        : $(FC)"
	@echo "Flags             : $(FFLAGS)"
	@echo "Bibliotecas       : $(LIBS)"
	@echo "Executavel        : $(TARGET)"
endif

clean:
ifeq ($(DETECTED_OS),Windows)
	@if exist "$(TARGET)" del /Q /F "$(TARGET)"
	@if exist "*.o" del /Q /F *.o
	@if exist "*.mod" del /Q /F *.mod
	@echo [Makefile] Arquivos de compilacao removidos.
else
	@rm -f $(TARGET) $(OBJ) $(MODS) *.mod
	@echo "[Makefile] Arquivos de compilacao removidos."
endif
