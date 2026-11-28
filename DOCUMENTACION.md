# Documentación completa del simulador de propagación de calor

## 1. Introducción

Este proyecto es una aplicación de simulación numérica que compara la propagación de calor en una placa bidimensional mediante dos modos de ejecución:

- **Secuencial:** una sola ruta de ejecución.
- **Paralelo:** ejecución con OpenMP y todos los hilos disponibles reportados por el sistema.

La aplicación combina un nucleo de calculo desarrollado en C++ con una interfaz web interactiva desarrollada en Streamlit. Permite configurar temperaturas, cantidades de iteraciónes y ubicación de una fuente termica, ejecutar ambos metodos y visualizar los resultados como una matriz de temperaturas representada mediante una escala de colores.


## 2. Objetivos

### 2.1 Objetivo general

Desarrollar una simulación de propagación de calor que permita comparar y medir el rendimiento de una implementación secuencial frente a una implementación paralela con OpenMP.

### 2.2 Objetivos especificos

1. Modelar una placa rectangular con 50 filas y 50 columnas.
2. Aplicar un modelo explicito de diferencias finitas para estimar la temperatura de cada celda interior.
3. Mantener una fuente de calor fija durante la simulación.
4. Ejecutar el calculo en modo secuencial y paralelo.
6. Medir el tiempo de ejecución y calcular el speedup.
7. Mostrar los resultados en una interfaz web interactiva.
8. Permitir selecciónar visualmente la posición de la fuente sobre la placa.

## 3. Alcance funciónal

La aplicación permite:

- Definir la temperatura inicial uniforme de la placa.
- Definir la temperatura de la fuente.
- Definir el numero de iteraciónes.
- Selecciónar la fila y la columna de la fuente haciendo clic sobre la visualización.
- Ejecutar simultaneamente ambas implementaciónes.
- Mostrar dos placas lado a lado.
- Visualizar el tiempo secuencial, el tiempo paralelo y el factor de aceleración.


No se solicita una solución de la ecuación a nivel continuo ni se proporcióna un marco temporal fisico con unidades temporales explicitas. Cada iteración representa un paso discreto del modelo.

## 4. Arquitectura general

```text
USUARIO
   |
   v
STREAMLIT (frontend/app.py)
   |
   | proceso por subprocess
   v
SIMULADOR C++ (backend/src/main.cpp)
   |
   +-- Modo 1: loops secuenciales
   +-- Modo 2: regiones OpenMP
   |
   v
CSV temporal con la matriz final
   |
   v
pandas -> NumPy -> imagen matplotlib/Pillow
   |
   v
visualización en navegador
```

### 4.1 Componentes

| Componente | Tecnologia | Responsabilidad |
|---|---|---|
| Interfaz | Python, Streamlit | Formularios, coordinación de ejecución y visualización |
| Procesamiento numerico | C++17 | Inicialización y evolución de la placa |
| Paralelismo | OpenMP | Distribución del trabajo por hilos |
| Datos tabulares | CSV, pandas | Intercambio de matrices y lectura de resultados |
| Imagenes | NumPy, Matplotlib, Pillow | Conversion de matrices a mapas de calor |
| Contenedores | Docker, Docker Compose | Entorno reproducible |

## 5. Modelo matematico

### 5.1 Estructura de la placa

La placa se representa mediante dos matrices de 50 x 50:

- `placa_actual`: estado de la iteración actual.
- `placa_siguiente`: estado calculado para la siguiente iteración.

Los indices validos son:

- Filas: `0` a `49`.
- Columnas: `0` a `49`.

Todas las celdas interiores se inicializan con la temperatura inicial. Las celdas que pertenecen al area circular de la fuente se inicializan con la temperatura de la fuente.

### 5.2 Ecuación discreta

Para cada celda interior `(i, j)` se utiliza el metodo explicito:

```text
T_siguiente[i][j] =
    T_actual[i][j]
    + ALFA * (
        T_actual[i+1][j]
        + T_actual[i-1][j]
        + T_actual[i][j+1]
        + T_actual[i][j-1]
        - 4 * T_actual[i][j]
      )
```

La constante implementada es:

```text
ALFA = 0.2
```

Este esquema utiliza los cuatro vecinos cardinales de la celda. Por este motivo, el calculo comienza en `i = 1` y termina en `i = FILAS - 2`, excluyendo los bordes. Lo mismo ocurre con las columnas.

### 5.3 Condiciónes de borde

El codigo no aplica una ecuación de evolución a los bordes interiorizados de la grilla. En cada iteración, los bordes permanecen determinados por su estado previo, salvo que la fuente tenga un radio que alcance la zona.

La fuente se vuelve a fijar en cada iteración dentro de un radio circular de 2 celdas alrededor de `(coord_i, coord_j)`:

```text
(i - coord_i)^2 + (j - coord_j)^2 <= radio^2
```

Las coordenadas de la fuente son validadas por el frontend para mantenerse dentro de `[0, 49]`.

### 5.4 Simulación actual

La interfaz utiliza, de manera predeterminada:

- Temperatura inicial: `20.0 °C`.
- Temperatura de la fuente: `500.0 °C`.
- Fuente ubicada inicialmente en: fila `25`, columna `25`.
- Iteraciónes: `300`.

Los controles y el backend validan:

- Temperaturas finitas, no inferiores a `-273.15 °C` y dentro del rango numerico seguro de `double`.
- Iteraciónes enteras entre `1` y `2.147.483.647`.
- Fila y columna enteras entre `0` y `49`.
- Modo de ejecución igual a `1` (secuencial) o `2` (paralelo).
- Ruta de salida no vacia; el backend informa si no puede crear o escribir el CSV.

La interfaz muestra el error y detiene la solicitud antes de compilar o ejecutar C++ si algun parametro no es valido. El ejecutable tambien repite las validaciónes para rechazar invocaciónes directas mal formadas.

## 6. Implementación del nucleo C++

### 6.1 Codigo fuente

El nucleo principal se encuentra en [`backend/src/main.cpp`](backend/src/main.cpp).

### 6.2 Argumentos de linea de comandos

El ejecutable acepta seis argumentos obligatorios y un argumento opciónal:

```text
simulador_calor
    <temperatura_inicial>
    <temperatura_fuente>
    <fila_fuente>
    <columna_fuente>
    <iteraciónes>
    <modo>
    [archivo_salida]
```

| Argumento | Tipo | Descripción |
|---|---|---|
| Temperatura inicial | `double` | Valor inicial de todas las celdas |
| Temperatura fuente | `double` | Temperatura fija del nucleo termico |
| Fila fuente | `int` | Fila central de la fuente |
| Columna fuente | `int` | Columna central de la fuente |
| Iteraciónes | `int` | Numero de pasos temporales |
| Modo | `int` | `1` secuencial o `2` paralelo |
| Archivo salida | `string` | Ruta opciónal del CSV final |



### 6.3 Inicialización

La función `inicializarPlaca`:

1. Llena toda la matriz con la temperatura inicial.
2. Calcula los limites locales alrededor de la fuente.
3. Recorta esos limites si la fuente esta cerca de un borde.
4. Aplica la temperatura fuente a las celdas contenidas dentro del radio circular.

### 6.4 Exportación CSV

La función `guardarCSV` crea un archivo de texto donde:

- Cada fila representa una fila de la placa.
- Cada columna representa una celda.
- Los valores tienen dos decimales.
- Los campos estan separados por comas.
- Las filas finalizan con un salto de linea.

Ejemplo conceptual:

```csv
20.00,20.00,20.00
20.00,45.20,20.00
20.00,20.00,20.00
```

### 6.5 Modo secuencial

El modo `1` ejecuta:

```text
para cada iteración:
    para cada celda interior:
        calcular nuevo valor
    fijar nuevamente la fuente
    intercambiar placa_actual por placa_siguiente
```

Al finalizar informa por salida estandar:

```text
Tiempo Secuencial: <segundos>
```

### 6.6 Modo paralelo

El modo `2` utiliza OpenMP:

```cpp
omp_set_num_threads(omp_get_max_threads());

#pragma omp parallel
{
    // Iteraciónes ejecutadas por todos los hilos
    #pragma omp for
    // Distribución de las filas interiores

    #pragma omp for
    // Distribución de las celdas de la fuente

    #pragma omp single
    // Un unico hilo reemplaza la matriz
}
```

La directiva `#pragma omp for` divide las filas disponibles entre los hilos. La copia completa de la matriz se realiza una sola vez por iteración gracias a `#pragma omp single`.

Al finalizar informa:

```text
Tiempo Paralelo: <segundos>
```



## 7. Interfaz con Streamlit

### 7.1 Codigo fuente

La interfaz se encuentra en [`frontend/app.py`](frontend/app.py).

### 7.2 Diseño

La interfaz presenta:

- Una barra lateral estrecha con parametros fisicos.
- Dos columnas principales de igual tamaño.
- Una placa secuencial a la izquierda.
- Una placa paralela a la derecha.
- Indicadores de tiempo y speedup.

### 7.3 Controles

En la barra lateral hay tres controles:

1. Temperatura inicial.
2. Temperatura de fuente.
3. Tiempo representado como cantidad de iteraciónes.

El punto actual de propagación se muestra con fila y columna y puede modificarse haciendo clic en cualquiera de las dos placas.

### 7.4 Ejecución automatica del backend

La función `preparar_backend()` verifica si el binario existe y si es mas antiguo que el codigo fuente. Si hace falta, ejecuta:

```powershell
g++ -std=c++17 -O2 -fopenmp backend/src/main.cpp -o backend/bin/simulador_calor
```

En Windows el nombre esperado termina en `.exe`; en sistemas Unix se utiliza `simulador_calor`.

### 7.5 Ejecución de ambos metodos

La interfaz utiliza `ThreadPoolExecutor` con dos trabajadores. Por eso:

- El proceso secuencial se lanza en un hilo de Python.
- El proceso paralelo se lanza en otro hilo de Python.
- Ambos ejecutables C++ se supervisan y muestran sus resultados apenas finalizan.

Cada ejecución ocurre en un directorio temporal. El resultado se escribe en un CSV temporal y se elimina junto con el directorio al finalizar.

### 7.6 Lectura de tiempos

La salida estandar de C++ se analiza con una expresion regular:

```text
Tiempo.*:\s*([0-9.]+)
```

Si no puede encontrar el valor, considera fallida la lectura de resultados.

### 7.7 Calculo del speedup

El speedup mostrado por la interfaz es:

```text
speedup = tiempo_secuencial / tiempo_paralelo
```

Interpretación:

| Speedup | Interpretación |
|---|---|
| Menor que `1` | La ejecución paralela fue mas lenta |
| Igual a `1` | Sin mejora observable |
| Mayor que `1` | La ejecución paralela fue mas rapida |
| Aproximadamente `n` | Tiempo aproximado a `n` veces menor |

La relación depende del procesador, el sistema operativo, la cantidad de hilos y las condiciónes de carga del equipo.

### 7.8 Representación visual

`matriz_a_imagen()` realiza:

1. Normaliza los valores entre la temperatura inicial y el mayor entre temperatura inicial mas uno y temperatura fuente.
2. Convierte cada valor a un color de la paleta `inferno`.
3. Amplia la imagen a `1000 x 1000` pixeles sin interpolación.
4. Superpone una cuadricula.
5. Marca la fuente con dos circulos rojos.

La placa base, mostrada antes de una simulación, contiene la temperatura inicial en todas las celdas.

### 7.9 Persistencia de estado

La interfaz utiliza `st.session_state` para conservar:

- `coord_i`: fila selecciónada.
- `coord_j`: columna selecciónada.
- `resultados_simulación`: matrices, tiempos y parametros utilizados.

Al cambiar la posición de la fuente, se borran los resultados previos para evitar mostrar datos asociados a otra configuración.


## 8. Datos de ejemplo

La carpeta [`data/`](data/) contiene:
- [`resultado_secuencial.csv`](data/resultado_secuencial.csv)
- [`resultado_paralelo.csv`](data/resultado_paralelo.csv)

Ambos archivos contienen una matriz de 50 filas por 50 columnas, que coincide con `FILAS`, `COLUMNAS` y `MATH_SIZE`. Son resultados de ejemplo generados con temperatura inicial `20 °C`, temperatura de fuente `500 °C`, posición `(25, 25)` y `10` iteraciónes. Las matrices secuencial y paralela coinciden.

Las ejecuciónes de la interfaz escriben sus CSV en directorios temporales. Los dos archivos de `data/` son ejemplos persistentes y no se sobrescriben al usar la interfaz.

## 9. Contenerización

### 9.1 Imagen Docker

El [`Dockerfile`](Dockerfile) utiliza `ubuntu:22.04` y instala:

- `g++`
- `gcc`
- CMake
- OpenMPI y las bibliotecas de desarrollo
- Python 3
- pip
- Streamlit
- Matplotlib
- pandas
- NumPy
- Pillow
- `streamlit-image-coordinates`
- utilidades varias

Tambien configura:

- Zona horaria: `America/Argentina/Cordoba`.
- Directorio de trabajo: `/home`.
- Raiz web: `/home`.

Durante la construcción:

1. Copia el codigo C++ a `/tmp/simulador_calor.cpp`.
2. Lo compila con `-O2 -fopenmp`.
3. Lo instala como `/usr/local/bin/simulador_calor`.
4. Elimina el codigo temporal.

El `ENTRYPOINT` mantiene el contenedor vivo ejecutando `tail -f /dev/null`.

### 9.2 Docker Compose

El [`docker-compose.yml`](docker-compose.yml) define el servicio `simulador_openmp`.

Configuración:

- Construye desde el directorio actual.
- Utiliza el Dockerfile local.
- Monta el proyecto completo en `/home`.
- Publica el puerto `8501` del contenedor en el puerto `8501` del host.

## 10. Instalación y ejecución

### 10.1 Ejecución local en Windows

1. Instalar Python 3.
2. Instalar un compilador compatible con C++17 y OpenMP.
3. Instalar las dependencias:

```powershell
py -m pip install streamlit matplotlib pandas numpy pillow streamlit-image-coordinates
```

4. Ejecutar desde la raiz del proyecto:

```powershell
py -m streamlit run frontend/app.py
```

5. Abrir la dirección indicada por Streamlit, normalmente:

```text
http://localhost:8501
```

El primer uso intentara compilar el backend con `g++`.

### 10.2 Ejecución directa del backend

Ejemplo secuencial:

```powershell
backend\bin\simulador_calor.exe 20 500 25 25 300 1 resultado.csv
```

Ejemplo paralelo:

```powershell
backend\bin\simulador_calor.exe 20 500 25 25 300 2 resultado.csv
```

En Linux, reemplazar el nombre por `backend/bin/simulador_calor`.

### 10.3 Ejecución con Docker Compose

Desde la raiz del proyecto:

```powershell
docker compose up --build
```

Luego ingresar al contenedor:

```powershell
docker compose exec simulador_openmp bash
```

Dentro del contenedor iniciar Streamlit:

```bash
cd /home
streamlit run frontend/app.py --server.address=0.0.0.0 --server.port=8501
```

Acceder desde el navegador a:

```text
http://localhost:8501
```

Si el contenedor ya esta iniciado sin Streamlit, el servicio no ofrece automaticamente la interfaz web en esta configuración. El comando anterior es necesario porque el Docker Compose actual mantiene el contenedor ejecutando `tail`.

## 11. Flujo de una simulación

1. Streamlit carga el estado almacenado o crea valores predeterminados.
2. El usuario configura temperatura inicial, temperatura fuente e iteraciónes.
3. El usuario seleccióna la ubicación de la fuente sobre una placa.
4. Al presionar **SIMULAR**:
   - Se crea una placa neutra y se muestran dos spinners.
   - Se prepara o recompila el binario C++.
   - Se lanza un proceso secuencial.
   - Se lanza un proceso paralelo.
5. Cada proceso recibe los parametros por argumentos.
6. El programa C++ inicializa las matrices.
7. El modelo ejecuta todas las iteraciónes.
8. El resultado se escribe en un CSV temporal.
9. El proceso informa el tiempo medido.
10. Python lee la matriz y la convierte en imagen.
11. Streamlit muestra las placas y sus metricas.
12. Se calcula el speedup.

## 12. Rendimiento

### 12.1 Supuestos

El tiempo medido por C++ utiliza `omp_get_wtime()` y cubre desde antes de los bucles de simulación hasta inmediatamente despues de terminar el calculo y exportar los datos.

En el modo paralelo, `omp_get_wtime()` mide el tiempo desde el inicio hasta que finaliza el bloque paralelo.

### 12.2 Speedup efectivo

Debido a que la interfaz ejecuta ambos procesos en dos trabajadores separados de Python, los tiempos representan la ejecución real del simulador C++.

Los factores que pueden afectar el resultado son:

- Numero real de nucleos disponibles.
- Restricciónes de CPU del contenedor.
- Turbo Boost o frecuencia dinamica.
- Contención con otros procesos.
- Carga del sistema.
- Intercambio de memoria o recursos Docker.
- Sobrecarga de creación de hilos OpenMP.
- Comparación de tiempos con un tamaño pequeño de matriz.

## 13. Verificación y validación

### 13.1 Verificación de consistencia

La verificación mas directa consiste en comparar las matrices finales:

```text
resultado_secuencial.csv == resultado_paralelo.csv
```

Al estar implementados el mismo modelo y la misma carga auxiliar sin efecto numerico, ambos modos deberian producir matrices equivalentes dentro de la precision utilizada al guardar el CSV.

### 13.2 Casos de prueba recomendados

| Caso | Temperatura inicial | Temperatura fuente | Fuente | Iteraciónes | Resultado esperado |
|---|---:|---:|---|---:|---|
| Sin fuente efectiva | 20 | 20 | Centro | 300 | Sin cambios |
| Temperatura alta | 20 | 500 | Centro | 300 | Propagación radial |
| Fuente en esquina | 20 | 500 | (0,0) | 300 | Propagación hacia el interior |
| Una iteración | 20 | 500 | Centro | 1 | Solo vecinos inmediatos afectados |
| Fuente en borde | 20 | 500 | (49,49) | 300 | Fuente recortada al area disponible |

Para una iteración con fuente en el centro, se deben comparar los vecinos directos y la fuente con el valor esperado segun la ecuación.

### 13.3 Comando manual de prueba

```powershell
backend\bin\simulador_calor.exe 20 500 25 25 300 1 prueba_secuencial.csv
backend\bin\simulador_calor.exe 20 500 25 25 300 2 prueba_paralela.csv
```

Luego verificar:

- Ambos procesos retornan codigo cero.
- Ambos archivos contienen 50 filas.
- Cada fila contiene 50 valores separados por comas.
- Los valores estan dentro de un rango razonable.
- Los dos CSV coinciden.

## 14. Estructura del repositorio

```text
INTEGRADOR/
|-- backend/
|   |-- bin/
|   |   `-- simulador_calor
|   `-- src/
|       `-- main.cpp
|-- data/
|   |-- resultado_paralelo.csv
|   `-- resultado_secuencial.csv
|-- docs/
|   `-- CONTEXTO - Propagación de calor.pdf
`-- frontend/
    `-- app.py
|-- Dockerfile
|-- docker-compose.yml
|-- DOCUMENTACIóN.md
```

## 15. Descripción de archivos

| Archivo | Descripción |
|---|---|
| [`main.cpp`](backend/src/main.cpp) | Motor numerico C++ y gestion de OpenMP |
| [`app.py`](frontend/app.py) | Interfaz Streamlit y coordinación de procesos |
| [`Dockerfile`](Dockerfile) | Imagen Ubuntu y dependencias del proyecto |
| [`docker-compose.yml`](docker-compose.yml) | Servicio Docker con volumen y puerto |
| [`resultado_secuencial.csv`](data/resultado_secuencial.csv) | Resultado de ejemplo secuencial |
| [`resultado_paralelo.csv`](data/resultado_paralelo.csv) | Resultado de ejemplo paralelo |
| [`CONTEXTO - Propagación de calor.pdf`](docs/CONTEXTO%20-%20Propagaci%C3%B3n%20de%20calor.pdf) | Documento base de contexto |

## 16. Limitaciónes conocidas

1. **Tamaño fijo:** el motor esta limitado a una grilla de 50 x 50.
2. **Los bordes no reciben una ecuación particular.**
3. **El coeficiente de estabilidad no se configura desde la interfaz.**
4. **La carga auxiliar no modifica la ecuación debido al multiplicador cero.**
5. **El binario del repositorio puede no ser compatible con todos los sistemas operativos.**
6. **Docker Compose no inicia Streamlit automaticamente.**
7. **No existe un test unitario automatizado incluido en el repositorio.**
8. **No hay persistencia permanente de las simulaciónes de la interfaz.**


## 17. Posibles mejoras

- Parametrizar filas y columnas desde la interfaz.
- Agregar condiciónes de borde fisicas configurables.
- Calcular la estabilidad del esquema segun la constante `ALFA`.
- Eliminar la carga artificial o convertirla en una carga configurable.
- Medir un promedio de varias repeticiónes.
- Ejecutar OpenMP con un numero configurable de hilos.
- Incluir prueba de igualdad numérica entre modos.
- Incorporar exportación de imagenes.
- Guardar historico de simulaciónes.
- Configurar Streamlit como proceso principal de Docker Compose.

## 19. Requisitos de software

### Local

- Python 3
- g++ con soporte C++17
- OpenMP
- Streamlit
- Matplotlib
- pandas
- NumPy
- Pillow
- streamlit-image-coordinates

### Docker

- Docker Engine
- Docker Compose

## 20. Formula de intercambio entre matrices

En cada iteración se usan dos matrices. A partir de la matriz actual:

```text
placa_siguiente = operador(placa_actual)
placa_actual = placa_siguiente
```

Esto evita mezclar celdas nuevas con celdas antiguas dentro de la misma iteración. Sin embargo, no se hace una copia a una matriz temporal adiciónal: `placa_actual` pasa a apuntar conceptualmente al contenido reemplazado por `placa_siguiente`, pero el codigo utiliza vectores y realiza una asignación completa.

En el modo paralelo, `#pragma omp single` garantiza que la asignación sea realizada una sola vez despues de que todas las hebras hayan terminado de escribir la matriz siguiente.
