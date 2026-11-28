import base64
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

import matplotlib.cm as cm
import matplotlib.colors as mcolors
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw
import streamlit as st
from streamlit_image_coordinates import streamlit_image_coordinates

ROOT_DIR = Path(__file__).resolve().parent.parent
BACKEND_DIR = ROOT_DIR / "backend"
BACKEND_SOURCE = BACKEND_DIR / "src" / "main.cpp"
BACKEND_BINARY = BACKEND_DIR / "bin" / (
    "simulador_calor.exe" if os.name == "nt" else "simulador_calor"
)
DATA_SIZE = 1000
MATH_SIZE = 50
RADIO_FUENTE = 2
CELL_SIZE = DATA_SIZE // MATH_SIZE
TEMPERATURA_MINIMA = -273.15
TEMPERATURA_MAXIMA = sys.float_info.max / 8
MAX_ITERACIONES = 2_147_483_647

st.set_page_config(
    page_title="Simulador de Calor OpenMP",
    layout="wide",
    page_icon="🔥",
    initial_sidebar_state="expanded",
)

st.markdown(
    """
    <style>
    /* Ocultamos el header nativo de Streamlit para subir el contenido */
    header[data-testid="stHeader"] { display: none !important; }
    .block-container { padding-top: 1rem !important; }

    [data-testid="stAppViewContainer"] { background: #0e1117; color: #fafafa; }
    [data-testid="stSidebar"] {
        background: #262730;
        border-right: 1px solid #363843;
        width: 300px !important;
        min-width: 300px !important;
        max-width: 300px !important;
        flex: 0 0 300px !important;
        margin-left: 0 !important;
        transform: none !important;
        visibility: visible !important;
    }
    [data-testid="stSidebarCollapseButton"],
    [data-testid="stSidebarCollapsedControl"],
    [data-testid="collapsedControl"] { display: none !important; }
    
    [data-testid="stFormSubmitButton"] button, .stButton > button[kind="primary"] {
        color: white; background: #ff4b4b; border-color: #ff4b4b; font-weight: 650; min-height: 3.5rem; font-size: 1.1rem;
    }
    .plate-title { margin: 0 0 1rem; text-align: center; font-size: 1.3rem; font-weight: 700; color: #e5e7eb; }
    
    /* Contenedor principal de la placa para overlay absoluto */
    .plate-frame {
        position: relative; width: 100%; aspect-ratio: 1 / 1; overflow: hidden;
        border: 2px solid #3d404b; border-radius: 0.5rem; background: #1a1c23;
    }
    
    /* Contenedor del spinner superpuesto */
    .plate-loader-overlay {
        position: absolute; inset: 0; z-index: 10;
        display: flex; flex-direction: column; align-items: center; justify-content: center; gap: 1rem;
        color: #fafafa; background: transparent;
    }
    .plate-spinner {
        width: 60px; height: 60px; border: 5px solid rgba(255, 255, 255, 0.15);
        border-left-color: #ff4b4b; border-radius: 50%; animation: spin 0.8s linear infinite;
    }
    @keyframes spin { to { transform: rotate(360deg); } }
    
    .metric-card {
        display: flex; align-items: center; gap: 1rem; margin-top: 1rem; padding: 1.2rem;
        border: 1px solid #3d404b; border-left: 4px solid #eab308; border-radius: 0.5rem; background: #1e2027;
    }
    .metric-card.parallel { border-left-color: #22c55e; }
    .metric-value { margin-top: 0.2rem; color: #facc15; font-family: monospace; font-size: 1.6rem; font-weight: 750; }
    .metric-card.parallel .metric-value { color: #4ade80; }
    .speedup-badge { margin-left: auto; padding: 0.3rem 0.8rem; border: 1px solid #166534; border-radius: 999px; color: #4ade80; background: #14532d66; font-size: 0.85rem; font-weight: 700; }
    </style>
    """,
    unsafe_allow_html=True,
)

if "coord_i" not in st.session_state: st.session_state["coord_i"] = MATH_SIZE // 2
if "coord_j" not in st.session_state: st.session_state["coord_j"] = MATH_SIZE // 2
if "resultados_simulacion" not in st.session_state:
    st.session_state["resultados_simulacion"] = {"secuencial": None, "paralelo": None, "parametros": None}

def validar_parametros(temp_inicial, temp_fuente, fila, columna, iteraciones):
    def validar_temperatura(nombre, valor):
        try:
            temperatura = float(valor)
        except (TypeError, ValueError, OverflowError) as error:
            raise ValueError(f"{nombre} debe ser un numero valido.") from error
        if not math.isfinite(temperatura):
            raise ValueError(f"{nombre} debe ser un numero finito.")
        if temperatura < TEMPERATURA_MINIMA:
            raise ValueError(f"{nombre} no puede ser menor que {TEMPERATURA_MINIMA} °C.")
        if temperatura > TEMPERATURA_MAXIMA:
            raise ValueError(f"{nombre} excede el limite numerico admitido.")
        return temperatura

    def validar_entero(nombre, valor, minimo, maximo):
        if isinstance(valor, bool):
            raise ValueError(f"{nombre} debe ser un numero entero.")
        try:
            numero = float(valor)
        except (TypeError, ValueError, OverflowError) as error:
            raise ValueError(f"{nombre} debe ser un numero entero.") from error
        if not math.isfinite(numero) or not numero.is_integer():
            raise ValueError(f"{nombre} debe ser un numero entero.")
        numero = int(numero)
        if not minimo <= numero <= maximo:
            raise ValueError(f"{nombre} debe estar entre {minimo} y {maximo}.")
        return numero

    return {
        "t_ini": validar_temperatura("La temperatura inicial", temp_inicial),
        "t_fuen": validar_temperatura("La temperatura de la fuente", temp_fuente),
        "fila": validar_entero("La fila de la fuente", fila, 0, MATH_SIZE - 1),
        "columna": validar_entero("La columna de la fuente", columna, 0, MATH_SIZE - 1),
        "iteraciones": validar_entero("La cantidad de iteraciones", iteraciones, 1, MAX_ITERACIONES),
    }

def preparar_backend():
    if not BACKEND_BINARY.is_file() or BACKEND_SOURCE.stat().st_mtime > BACKEND_BINARY.stat().st_mtime:
        subprocess.run(["g++", "-std=c++17", "-O2", "-fopenmp", str(BACKEND_SOURCE), "-o", str(BACKEND_BINARY)], check=True)
    return BACKEND_BINARY

def matriz_a_imagen(matriz, temp_inicial, temp_fuente, coord_i, coord_j):
    valores = np.asarray(matriz, dtype=float)
    norm = mcolors.Normalize(vmin=temp_inicial, vmax=max(temp_inicial + 1, temp_fuente), clip=True)
    pixeles = (cm.inferno(norm(valores))[:, :, :3] * 255).astype(np.uint8)
    
    img_base = Image.fromarray(pixeles)
    img_grande = img_base.resize((DATA_SIZE, DATA_SIZE), resample=Image.Resampling.NEAREST)
    img_rgba = img_grande.convert("RGBA")
    
    capa_cuadricula = Image.new("RGBA", img_rgba.size, (0, 0, 0, 0))
    dibujo_cuadricula = ImageDraw.Draw(capa_cuadricula)
    grid_color = (255, 255, 255, 30)
    for i in range(0, DATA_SIZE, CELL_SIZE):
        dibujo_cuadricula.line([(i, 0), (i, DATA_SIZE)], fill=grid_color, width=1)
        dibujo_cuadricula.line([(0, i), (DATA_SIZE, i)], fill=grid_color, width=1)
    
    img_rgba = Image.alpha_composite(img_rgba, capa_cuadricula)
    dibujo = ImageDraw.Draw(img_rgba)

    cx = int(coord_j * CELL_SIZE) + (CELL_SIZE // 2)
    cy = int(coord_i * CELL_SIZE) + (CELL_SIZE // 2)
    dibujo.ellipse((cx - 15, cy - 15, cx + 15, cy + 15), fill=(255, 75, 75, 60))
    dibujo.ellipse((cx - 4, cy - 4, cx + 4, cy + 4), fill=(255, 75, 75, 255))
    
    return img_rgba.convert("RGB")

def generar_placa_neutra(temp_ini, temp_fuen):
    matriz = np.full((MATH_SIZE, MATH_SIZE), temp_ini, dtype=float)
    return matriz_a_imagen(matriz, temp_ini, temp_fuen, st.session_state["coord_i"], st.session_state["coord_j"])

def image_to_base64(img):
    buf = BytesIO()
    img.save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode("utf-8")

def mostrar_loader_con_fondo(contenedor, img, texto):
    b64 = image_to_base64(img)
    contenedor.markdown(
        f"""
        <div class="plate-frame">
            <img src="data:image/png;base64,{b64}" style="width: 100%; height: 100%; object-fit: cover; filter: blur(8px) brightness(0.4);" />
            <div class="plate-loader-overlay">
                <div class="plate-spinner"></div>
                <div style="font-weight: 700; font-size: 1.2rem; text-shadow: 0 2px 4px rgba(0,0,0,0.8);">{texto}</div>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

def ejecutar_metodo(ejecutable, modo, parametros):
    modos = {"secuencial": "1", "paralelo": "2"}
    if modo not in modos:
        raise ValueError(f"Modo de simulacion no valido: {modo}")
    modo_numero = modos[modo]
    with tempfile.TemporaryDirectory(prefix=f"simulacion_{modo}_") as directorio:
        archivo_resultado = Path(directorio) / f"resultado_{modo}.csv"
        proceso = subprocess.run(
            [str(ejecutable), str(parametros["t_ini"]), str(parametros["t_fuen"]), str(parametros["fila"]), str(parametros["columna"]), str(parametros["iteraciones"]), modo_numero, str(archivo_resultado)],
            cwd=BACKEND_DIR, capture_output=True, text=True, check=False,
        )
        if proceso.returncode != 0: raise RuntimeError(proceso.stderr.strip() or proceso.stdout.strip())
        
        tiempo = float(re.search(r"Tiempo.*:\s*([0-9.]+)", proceso.stdout).group(1))
        matriz = pd.read_csv(archivo_resultado, header=None).to_numpy(dtype=float)
        return {"matriz": matriz, "segundos": tiempo}

def mostrar_metrica(contenedor, resultado, modo, speedup=None):
    if not resultado or "error" in resultado: return
    badge = f'<div class="speedup-badge">Speedup: {speedup:.2f}×</div>' if modo == "paralelo" and speedup else ""
    clase = "parallel" if modo == "paralelo" else ""
    contenedor.markdown(
        f"""
        <div class="metric-card {clase}">
            <div style="font-size: 2.2rem;">⏱️</div>
            <div>
                <div style="color:#a4a6b0; font-size:0.75rem; font-weight:700; text-transform:uppercase;">Tiempo propagación</div>
                <div class="metric-value">= {resultado["segundos"]:.4f} s</div>
            </div>
            {badge}
        </div>
        """,
        unsafe_allow_html=True,
    )

with st.sidebar:
    
    st.header("⚙️ Parámetros Físicos")
    t_ini = st.number_input("Temperatura inicial (°C)", min_value=TEMPERATURA_MINIMA, value=20.0, step=1.0)
    t_fuen = st.number_input("Temperatura fuente (°C)", min_value=TEMPERATURA_MINIMA, value=500.0, step=10.0)
    iters = st.number_input("Tiempo (iteraciones)", min_value=1, max_value=MAX_ITERACIONES, value=300, step=50)

    st.markdown("---")
    st.markdown(f"**📍 Punto de propagación actual**\n\nFila: **{st.session_state['coord_i']}** | Columna: **{st.session_state['coord_j']}**")
    st.info("Toca sobre donde desea ubicar la propagación térmica.")
    btn_simular = st.button("SIMULAR", type="primary", use_container_width=True)

try:
    parametros = validar_parametros(
        t_ini,
        t_fuen,
        st.session_state["coord_i"],
        st.session_state["coord_j"],
        iters,
    )
except ValueError as error:
    st.error(f"Parametros invalidos: {error}")
    st.stop()

col_sec, col_par = st.columns(2, gap="large")
with col_sec:
    st.markdown('<div class="plate-title">Modo Secuencial (1 Hilo)</div>', unsafe_allow_html=True)
    area_img_sec = st.empty()
    area_met_sec = st.empty()
with col_par:
    st.markdown('<div class="plate-title">Modo Paralelo (OpenMP)</div>', unsafe_allow_html=True)
    area_img_par = st.empty()
    area_met_par = st.empty()

resultados = st.session_state["resultados_simulacion"]

if btn_simular:
    resultados = {"secuencial": None, "paralelo": None, "parametros": parametros.copy()}
    st.session_state["resultados_simulacion"] = resultados

    img_fondo = generar_placa_neutra(t_ini, t_fuen)
    mostrar_loader_con_fondo(area_img_sec, img_fondo, "Procesando Secuencial...")
    mostrar_loader_con_fondo(area_img_par, img_fondo, "Procesando OpenMP...")

    try:
        ejecutable = preparar_backend()
    except Exception as error:
        st.error(str(error))
        st.stop()

    with ThreadPoolExecutor(max_workers=2) as executor:
        f_sec = executor.submit(ejecutar_metodo, ejecutable, "secuencial", parametros)
        f_par = executor.submit(ejecutar_metodo, ejecutable, "paralelo", parametros)
        
        # CORRECCIÓN: El bucle gira hasta que AMBOS resultados se hayan llenado
        while resultados["secuencial"] is None or resultados["paralelo"] is None:
            
            if f_par.done() and resultados["paralelo"] is None:
                try:
                    resultados["paralelo"] = f_par.result()
                    img = matriz_a_imagen(resultados["paralelo"]["matriz"], t_ini, t_fuen, parametros["fila"], parametros["columna"])
                    area_img_par.image(img, use_container_width=True)
                    mostrar_metrica(area_met_par, resultados["paralelo"], "paralelo")
                except Exception as e:
                    area_img_par.error(f"Error: {e}")
                    resultados["paralelo"] = {"error": True}
                
            if f_sec.done() and resultados["secuencial"] is None:
                try:
                    resultados["secuencial"] = f_sec.result()
                    img = matriz_a_imagen(resultados["secuencial"]["matriz"], t_ini, t_fuen, parametros["fila"], parametros["columna"])
                    area_img_sec.image(img, use_container_width=True)
                    mostrar_metrica(area_met_sec, resultados["secuencial"], "secuencial")
                except Exception as e:
                    area_img_sec.error(f"Error: {e}")
                    resultados["secuencial"] = {"error": True}
            
            time.sleep(0.1)

    st.session_state["resultados_simulacion"] = resultados
    
    if resultados["secuencial"] and resultados["paralelo"] and "error" not in resultados["secuencial"] and "error" not in resultados["paralelo"]:
        sp = resultados["secuencial"]["segundos"] / resultados["paralelo"]["segundos"]
        mostrar_metrica(area_met_par, resultados["paralelo"], "paralelo", speedup=sp)
        st.toast(f"¡Cálculo finalizado! Aceleración lograda: {sp:.2f}×", icon="✅")

else:
    param_res = resultados["parametros"] or parametros
    placa_base = generar_placa_neutra(param_res["t_ini"], param_res["t_fuen"])
    
    with area_img_sec:
        img_s = matriz_a_imagen(resultados["secuencial"]["matriz"], param_res["t_ini"], param_res["t_fuen"], st.session_state["coord_i"], st.session_state["coord_j"]) if resultados["secuencial"] else placa_base
        c_sec = streamlit_image_coordinates(img_s, key="p_sec", use_column_width=True)
    with area_img_par:
        img_p = matriz_a_imagen(resultados["paralelo"]["matriz"], param_res["t_ini"], param_res["t_fuen"], st.session_state["coord_i"], st.session_state["coord_j"]) if resultados["paralelo"] else placa_base
        c_par = streamlit_image_coordinates(img_p, key="p_par", use_column_width=True)

    clic = max([c for c in (c_sec, c_par) if c], key=lambda x: x.get("unix_time", 0), default=None)
    
    if clic and clic.get("width"):
        nueva_j = max(0, min(int(clic["x"] * MATH_SIZE / clic["width"]), MATH_SIZE - 1))
        nueva_i = max(0, min(int(clic["y"] * MATH_SIZE / clic["height"]), MATH_SIZE - 1))
        
        if nueva_i != st.session_state["coord_i"] or nueva_j != st.session_state["coord_j"]:
            st.session_state["coord_i"], st.session_state["coord_j"] = nueva_i, nueva_j
            st.session_state["resultados_simulacion"] = {"secuencial": None, "paralelo": None, "parametros": None}
            st.rerun()

    if resultados["secuencial"]:
        mostrar_metrica(area_met_sec, resultados["secuencial"], "secuencial")
        sp = resultados["secuencial"]["segundos"] / resultados["paralelo"]["segundos"] if resultados["paralelo"] else None
        mostrar_metrica(area_met_par, resultados["paralelo"], "paralelo", speedup=sp)