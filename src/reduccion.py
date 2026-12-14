#!/usr/bin/env python3
"""
Reducción polinomial 3-Dimensional Matching (3DM) -> PARTITION
(Garey y Johnson, 1979, Teorema 3.5).

Uso:
    python3 reduccion.py entrada_3dm.json [-o salida_partition.json]
                         [--matching matching.json] [--verificar]

Entrada (JSON):
    {
      "W": ["w1", "w2"], "X": ["x1", "x2"], "Y": ["y1", "y2"],
      "M": [["w1","x1","y1"], ["w2","x2","y2"], ...]
    }

Salida (JSON): instancia de PARTITION con los tamaños de A = {a_1..a_k, b_1, b_2}.
Los tamaños se emiten como enteros (pueden ser muy grandes) y también como
cadena decimal y como cadena binaria separada por zonas, para que cualquier
lector JSON (aunque no soporte enteros grandes) pueda leerlos sin pérdida.
"""

import argparse
import json
import sys
from itertools import combinations


# --------------------------------------------------------------------------
# Lectura y validación de la instancia 3DM
# --------------------------------------------------------------------------

class InstanciaInvalida(Exception):
    pass


def leer_3dm(datos):
    """Valida el diccionario de entrada y lo devuelve normalizado."""
    if not isinstance(datos, dict):
        raise InstanciaInvalida("La entrada debe ser un objeto JSON")
    for clave in ("W", "X", "Y", "M"):
        if clave not in datos:
            raise InstanciaInvalida(f"Falta la clave '{clave}'")
        if not isinstance(datos[clave], list):
            raise InstanciaInvalida(f"'{clave}' debe ser una lista")
    W, X, Y = list(datos["W"]), list(datos["X"]), list(datos["Y"])
    for nombre, conj in (("W", W), ("X", X), ("Y", Y)):
        if not all(isinstance(e, (str, int)) for e in conj):
            raise InstanciaInvalida(f"{nombre} solo admite cadenas o enteros")
    M = [_leer_terna(t) for t in datos["M"]]

    q = len(W)
    if len(X) != q or len(Y) != q:
        raise InstanciaInvalida("|W|, |X| e |Y| deben ser iguales")
    for nombre, conj in (("W", W), ("X", X), ("Y", Y)):
        if len(set(conj)) != len(conj):
            raise InstanciaInvalida(f"{nombre} contiene elementos repetidos")
    if set(W) & set(X) or set(W) & set(Y) or set(X) & set(Y):
        raise InstanciaInvalida("W, X e Y deben ser disjuntos")
    sW, sX, sY = set(W), set(X), set(Y)
    for t in M:
        if len(t) != 3 or t[0] not in sW or t[1] not in sX or t[2] not in sY:
            raise InstanciaInvalida(f"Terna no válida: {list(t)}")
    if len(set(M)) != len(M):
        raise InstanciaInvalida("M contiene ternas repetidas")
    return W, X, Y, M


# --------------------------------------------------------------------------
# Algoritmo de reducción
# --------------------------------------------------------------------------

def _leer_terna(t):
    """Comprueba que t es una lista de tres cadenas o enteros y la devuelve como tupla."""
    if (not isinstance(t, (list, tuple)) or len(t) != 3
            or not all(isinstance(e, (str, int)) for e in t)):
        raise InstanciaInvalida(f"Terna no válida: {t}")
    return tuple(t)


def validar_matching(matching, q, M):
    """Comprueba que matching es un emparejamiento perfecto de la instancia."""
    if not isinstance(matching, list):
        raise InstanciaInvalida("El emparejamiento debe ser una lista de ternas")
    ternas = [_leer_terna(t) for t in matching]
    disponibles = set(M)
    for t in ternas:
        if t not in disponibles:
            raise InstanciaInvalida(f"La terna {list(t)} no está en M")
    if len(ternas) != q or any(len({t[i] for t in ternas}) != q for i in range(3)):
        raise InstanciaInvalida("Las ternas no cubren cada elemento exactamente una vez")


def reducir(W, X, Y, M):
    """
    Construye la instancia de PARTITION asociada a la instancia 3DM (W, X, Y, M).

    Cada tamaño se ve como un número binario de 3q zonas de p bits, con
    p = ceil(log2(k+1)). Las zonas, de izquierda a derecha, están etiquetadas
    w_1..w_q, x_1..x_q, y_1..y_q. Para la terna m_i = (w_f, x_g, y_h):

        s(a_i) = 2^{p(3q-f)} + 2^{p(2q-g)} + 2^{p(q-h)}

    (un 1 en el bit menos significativo de las zonas w_f, x_g, y_h).
    B = sum_{j=0}^{3q-1} 2^{pj}  (un 1 en cada zona)
    S = sum_i s(a_i)
    b_1 = 2S - B,   b_2 = S + B.
    """
    q, k = len(W), len(M)
    etiquetas = W + X + Y                      # zona 0 (izquierda) .. 3q-1
    zona = {e: j for j, e in enumerate(etiquetas)}

    # Casos degenerados (no tratados explícitamente en Garey y Johnson):
    #  - q = 0: el emparejamiento vacío es solución -> instancia SÍ fija.
    #  - algún elemento no aparece en ninguna terna: no hay emparejamiento
    #    -> instancia NO fija. Además garantiza b_1 > 0 en el caso general.
    if q == 0:
        return _instancia_trivial(True, q, k, "q = 0: el emparejamiento vacío es perfecto")
    cubiertos = {e for t in M for e in t}
    no_cubiertos = [e for e in etiquetas if e not in cubiertos]
    if no_cubiertos:
        return _instancia_trivial(
            False, q, k,
            f"Elementos sin ninguna terna: {no_cubiertos}; no existe emparejamiento")

    p = k.bit_length()                         # = ceil(log2(k+1)); k >= 1 aquí
    n_zonas = 3 * q
    n_bits = p * n_zonas

    def bit_zona(e):
        # La zona j (contando desde la izquierda) empieza en el bit p*(3q-1-j).
        return p * (n_zonas - 1 - zona[e])

    elementos = []
    S = 0
    for i, (w, x, y) in enumerate(M, start=1):
        s = (1 << bit_zona(w)) + (1 << bit_zona(x)) + (1 << bit_zona(y))
        S += s
        elementos.append({"nombre": f"a{i}", "terna": [w, x, y], "tam": s})

    B = sum(1 << (p * j) for j in range(n_zonas))
    b1 = 2 * S - B
    b2 = S + B
    elementos.append({"nombre": "b1", "terna": None, "tam": b1})
    elementos.append({"nombre": "b2", "terna": None, "tam": b2})

    for el in elementos:
        el["tam_decimal"] = str(el["tam"])
        el["tam_binario_zonas"] = binario_por_zonas(el["tam"], p, n_zonas)

    total = sum(el["tam"] for el in elementos)
    return {
        "problema": "PARTITION",
        "A": elementos,
        "suma_total": total,
        "objetivo_mitad": total // 2,
        "parametros": {
            "q": q, "k": k, "p": p,
            "zonas": etiquetas,
            "bits_por_numero": n_bits,
            "B": B, "B_decimal": str(B),
            "S": S, "S_decimal": str(S),
        },
    }


def _instancia_trivial(es_si, q, k, motivo):
    tams = [1, 1] if es_si else [1, 2]          # {1,1}: SÍ ; {1,2}: suma impar, NO
    A = [{"nombre": f"c{i+1}", "terna": None, "tam": t,
          "tam_decimal": str(t), "tam_binario_zonas": bin(t)[2:]}
         for i, t in enumerate(tams)]
    return {"problema": "PARTITION", "A": A, "suma_total": sum(tams),
            "objetivo_mitad": sum(tams) // 2,
            "parametros": {"q": q, "k": k, "caso_degenerado": motivo}}


def binario_por_zonas(n, p, n_zonas):
    """Representa n en binario agrupado en zonas de p bits (más un prefijo
    de desbordamiento si n ocupa más de p*n_zonas bits)."""
    bits = bin(n)[2:].zfill(p * n_zonas)
    exceso = len(bits) - p * n_zonas
    prefijo, cuerpo = bits[:exceso], bits[exceso:]
    zonas = [cuerpo[i:i + p] for i in range(0, len(cuerpo), p)]
    return (prefijo + "|" if prefijo else "") + " ".join(zonas)


# --------------------------------------------------------------------------
# Transformación de certificados (emparejamiento -> partición)
# --------------------------------------------------------------------------

def certificado_particion(instancia_partition, matching):
    """Dado un emparejamiento M' (lista de ternas), devuelve A' = {a_i : m_i en M'} U {b1}."""
    Mp = {tuple(t) for t in matching}
    # Con q = 0 la instancia fija es {c1, c2} y la partición es A' = {c1}.
    auxiliar = "c1" if instancia_partition["parametros"]["q"] == 0 else "b1"
    Ap = [el["nombre"] for el in instancia_partition["A"]
          if (el["terna"] is not None and tuple(el["terna"]) in Mp) or el["nombre"] == auxiliar]
    suma = sum(el["tam"] for el in instancia_partition["A"] if el["nombre"] in Ap)
    return {"A_prima": Ap, "suma_A_prima": suma,
            "es_particion_valida": 2 * suma == instancia_partition["suma_total"]}


# --------------------------------------------------------------------------
# Resolutores de fuerza bruta (solo para comprobar la equivalencia en
# instancias pequeñas; son exponenciales, como cabe esperar)
# --------------------------------------------------------------------------

def resolver_3dm(W, X, Y, M):
    q = len(W)
    for comb in combinations(M, q):
        if (len({t[0] for t in comb}) == q and len({t[1] for t in comb}) == q
                and len({t[2] for t in comb}) == q):
            return [list(t) for t in comb]
    return None


def resolver_partition(tams):
    """Subset-sum con conjunto de sumas alcanzables (apto para instancias pequeñas)."""
    total = sum(tams)
    if total % 2:
        return None
    objetivo = total // 2
    alcanzables = {0: []}
    for idx, t in enumerate(tams):
        nuevos = {}
        for s, sub in alcanzables.items():
            ns = s + t
            if ns <= objetivo and ns not in alcanzables and ns not in nuevos:
                nuevos[ns] = sub + [idx]
        alcanzables.update(nuevos)
        if objetivo in alcanzables:
            return alcanzables[objetivo]
    return alcanzables.get(objetivo)


# --------------------------------------------------------------------------
# Programa principal
# --------------------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(description="Reducción 3DM -> PARTITION (Garey y Johnson, Teorema 3.5)")
    ap.add_argument("entrada", help="fichero JSON con la instancia 3DM ('-' para stdin)")
    ap.add_argument("-o", "--salida", help="fichero JSON de salida (por defecto, stdout)")
    ap.add_argument("--matching", help="fichero JSON con un emparejamiento M' para transformarlo en A'")
    ap.add_argument("--verificar", action="store_true",
                    help="resuelve ambas instancias por fuerza bruta y comprueba que coinciden")
    args = ap.parse_args(argv)

    try:
        fuente = sys.stdin if args.entrada == "-" else open(args.entrada, encoding="utf-8")
        with fuente:
            datos = json.load(fuente)
        W, X, Y, M = leer_3dm(datos)
    except (OSError, ValueError, InstanciaInvalida) as e:
        print(f"Instancia 3DM no válida: {e}", file=sys.stderr)
        return 1

    resultado = reducir(W, X, Y, M)

    if args.matching:
        try:
            with open(args.matching, encoding="utf-8") as f:
                matching = json.load(f)
            validar_matching(matching, len(W), M)
        except (OSError, ValueError, InstanciaInvalida) as e:
            print(f"Emparejamiento no válido: {e}", file=sys.stderr)
            return 1
        resultado["certificado"] = certificado_particion(resultado, matching)

    if args.verificar:
        m = resolver_3dm(W, X, Y, M)
        tams = [el["tam"] for el in resultado["A"]]
        sol = resolver_partition(tams)
        resultado["verificacion"] = {
            "respuesta_3dm": m is not None,
            "emparejamiento_encontrado": m,
            "respuesta_partition": sol is not None,
            "A_prima_encontrado": None if sol is None else [resultado["A"][i]["nombre"] for i in sol],
            "respuestas_coinciden": (m is not None) == (sol is not None),
        }

    texto = json.dumps(resultado, indent=2, ensure_ascii=False)
    if args.salida:
        with open(args.salida, "w", encoding="utf-8") as f:
            f.write(texto + "\n")
    else:
        print(texto)
    return 0


if __name__ == "__main__":
    sys.exit(main())
