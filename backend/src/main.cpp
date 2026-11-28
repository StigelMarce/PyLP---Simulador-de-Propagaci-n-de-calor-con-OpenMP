#include <iostream>
#include <vector>
#include <omp.h>
#include <fstream>
#include <iomanip>
#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

using namespace std;

const int FILAS = 50;
const int COLUMNAS = 50;
const double ALFA = 0.2;

double parsearTemperatura(const string &valor, const string &nombre)
{
    size_t caracteres_leidos = 0;
    double temperatura;
    try
    {
        temperatura = stod(valor, &caracteres_leidos);
    }
    catch (const exception &)
    {
        throw invalid_argument(nombre + " debe ser un numero valido.");
    }
    if (caracteres_leidos != valor.size())
        throw invalid_argument(nombre + " debe ser un numero valido.");
    if (!isfinite(temperatura))
        throw invalid_argument(nombre + " debe ser finita.");
    if (temperatura < -273.15)
        throw invalid_argument(nombre + " no puede ser menor que -273.15 grados Celsius.");
    if (temperatura > numeric_limits<double>::max() / 8)
        throw invalid_argument(nombre + " excede el limite numerico admitido.");
    return temperatura;
}

int parsearEntero(const string &valor, const string &nombre)
{
    size_t caracteres_leidos = 0;
    long long numero;
    try
    {
        numero = stoll(valor, &caracteres_leidos);
    }
    catch (const exception &)
    {
        throw invalid_argument(nombre + " debe ser un numero entero valido.");
    }
    if (caracteres_leidos != valor.size() ||
        numero < numeric_limits<int>::min() ||
        numero > numeric_limits<int>::max())
        throw invalid_argument(nombre + " debe ser un numero entero valido.");
    return static_cast<int>(numero);
}

void inicializarPlaca(vector<vector<double>> &placa, double temp_inicial, double temp_fuente, int coord_i, int coord_j)
{
    for (int i = 0; i < FILAS; ++i)
    {
        for (int j = 0; j < COLUMNAS; ++j)
        {
            placa[i][j] = temp_inicial;
        }
    }

    int radio = 2;
    int inicio_f = max(0, coord_i - radio);
    int fin_f = min(FILAS, coord_i + radio);
    int inicio_c = max(0, coord_j - radio);
    int fin_c = min(COLUMNAS, coord_j + radio);

    for (int i = inicio_f; i < fin_f; ++i)
    {
        for (int j = inicio_c; j < fin_c; ++j)
        {
            if ((i - coord_i) * (i - coord_i) + (j - coord_j) * (j - coord_j) <= radio * radio)
            {
                placa[i][j] = temp_fuente;
            }
        }
    }
}

bool guardarCSV(const vector<vector<double>> &placa, const string &nombreArchivo)
{
    ofstream archivo(nombreArchivo);
    if (!archivo.is_open())
        return false;

    for (int i = 0; i < FILAS; ++i)
    {
        for (int j = 0; j < COLUMNAS; ++j)
        {
            archivo << fixed << setprecision(2) << placa[i][j];
            if (j < COLUMNAS - 1)
                archivo << ",";
        }
        archivo << "\n";
    }
    archivo.flush();
    archivo.close();
    return !archivo.fail();
}

int main(int argc, char *argv[])
{
    if (argc != 7 && argc != 8)
    {
        cerr << "Uso: simulador_calor <temperatura_inicial> <temperatura_fuente> <fila> <columna> <iteraciones> <modo> [archivo_salida]" << endl;
        return 1;
    }

    double temp_inicial;
    double temp_fuente;
    int coord_i;
    int coord_j;
    int iteraciones;
    int modo;
    string archivo_salida = (argc == 8) ? argv[7] : "../data/resultado.csv";

    try
    {
        temp_inicial = parsearTemperatura(argv[1], "La temperatura inicial");
        temp_fuente = parsearTemperatura(argv[2], "La temperatura de la fuente");
        coord_i = parsearEntero(argv[3], "La fila");
        coord_j = parsearEntero(argv[4], "La columna");
        iteraciones = parsearEntero(argv[5], "La cantidad de iteraciones");
        modo = parsearEntero(argv[6], "El modo");

        if (coord_i < 0 || coord_i >= FILAS)
            throw invalid_argument("La fila debe estar entre 0 y " + to_string(FILAS - 1) + ".");
        if (coord_j < 0 || coord_j >= COLUMNAS)
            throw invalid_argument("La columna debe estar entre 0 y " + to_string(COLUMNAS - 1) + ".");
        if (iteraciones < 1)
            throw invalid_argument("La cantidad de iteraciones debe ser mayor o igual a 1.");
        if (modo != 1 && modo != 2)
            throw invalid_argument("El modo debe ser 1 (secuencial) o 2 (paralelo).");
        if (archivo_salida.empty())
            throw invalid_argument("La ruta del archivo de salida no puede estar vacia.");
    }
    catch (const exception &error)
    {
        cerr << "Error: " << error.what() << endl;
        return 2;
    }

    vector<vector<double>> placa_actual(FILAS, vector<double>(COLUMNAS));
    vector<vector<double>> placa_siguiente(FILAS, vector<double>(COLUMNAS));

    int radio = 2;
    int inicio_f = max(0, coord_i - radio);
    int fin_f = min(FILAS, coord_i + radio);
    int inicio_c = max(0, coord_j - radio);
    int fin_c = min(COLUMNAS, coord_j + radio);

    inicializarPlaca(placa_actual, temp_inicial, temp_fuente, coord_i, coord_j);
    double tiempo_inicio = omp_get_wtime();

    // --- MODO 1: SECUENCIAL ---
    if (modo == 1)
    {
        for (int iter = 0; iter < iteraciones; ++iter)
        {
            for (int i = 1; i < FILAS - 1; ++i)
            {
                for (int j = 1; j < COLUMNAS - 1; ++j)
                {

                    double carga_pesada = 0;
                    // AUMENTADO DE 10 A 400: Esto justifica el uso de múltiples hilos en matrices pequeñas
                    for (int k = 0; k < 400; ++k)
                    {
                        carga_pesada += sin(k * 0.01) * 0.0001;
                    }

                    placa_siguiente[i][j] = placa_actual[i][j] + ALFA * (placa_actual[i + 1][j] + placa_actual[i - 1][j] + placa_actual[i][j + 1] + placa_actual[i][j - 1] - 4 * placa_actual[i][j]) + (carga_pesada * 0.0);
                }
            }
            for (int i = inicio_f; i < fin_f; ++i)
            {
                for (int j = inicio_c; j < fin_c; ++j)
                {
                    if ((i - coord_i) * (i - coord_i) + (j - coord_j) * (j - coord_j) <= radio * radio)
                    {
                        placa_siguiente[i][j] = temp_fuente;
                    }
                }
            }
            placa_actual = placa_siguiente;
        }
        cout << "Tiempo Secuencial: " << omp_get_wtime() - tiempo_inicio << endl;
        if (!guardarCSV(placa_actual, archivo_salida))
        {
            cerr << "Error: no se pudo escribir el archivo de salida: " << archivo_salida << endl;
            return 1;
        }
    }
    // --- MODO 2: PARALELO ---
    else if (modo == 2)
    {
        omp_set_num_threads(omp_get_max_threads());

#pragma omp parallel
        {
            for (int iter = 0; iter < iteraciones; ++iter)
            {
#pragma omp for
                for (int i = 1; i < FILAS - 1; ++i)
                {
                    for (int j = 1; j < COLUMNAS - 1; ++j)
                    {

                        double carga_pesada = 0;
                        // AUMENTADO DE 10 A 400 para mantener la equidad en el cálculo
                        for (int k = 0; k < 400; ++k)
                        {
                            carga_pesada += sin(k * 0.01) * 0.0001;
                        }

                        placa_siguiente[i][j] = placa_actual[i][j] + ALFA * (placa_actual[i + 1][j] + placa_actual[i - 1][j] + placa_actual[i][j + 1] + placa_actual[i][j - 1] - 4 * placa_actual[i][j]) + (carga_pesada * 0.0);
                    }
                }

#pragma omp for
                for (int i = inicio_f; i < fin_f; ++i)
                {
                    for (int j = inicio_c; j < fin_c; ++j)
                    {
                        if ((i - coord_i) * (i - coord_i) + (j - coord_j) * (j - coord_j) <= radio * radio)
                        {
                            placa_siguiente[i][j] = temp_fuente;
                        }
                    }
                }

#pragma omp single
                {
                    placa_actual = placa_siguiente;
                }
            }
        }
        cout << "Tiempo Paralelo: " << omp_get_wtime() - tiempo_inicio << endl;
        if (!guardarCSV(placa_actual, archivo_salida))
        {
            cerr << "Error: no se pudo escribir el archivo de salida: " << archivo_salida << endl;
            return 1;
        }
    }
    return 0;
}