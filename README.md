# Práctica: reducción 3DM → PARTITION

Implementación en Python 3 (sin dependencias externas) de la reducción polinomial de
3-Dimensional Matching a PARTITION (Garey y Johnson, 1979, Teorema 3.5).

## Uso

```bash
# Instancia 3DM (JSON) -> instancia PARTITION (JSON)
python3 reduccion.py ejemplos/si_q2.json -o salida.json

# Además, transformar un emparejamiento M' en la partición A' correspondiente
python3 reduccion.py ejemplos/si_q2.json --matching ejemplos/si_q2_matching.json

# Comprobar por fuerza bruta que las dos respuestas coinciden (solo instancias pequeñas)
python3 reduccion.py ejemplos/no_q2.json --verificar

# Pruebas automáticas (400 instancias aleatorias + certificados)
python3 test_reduccion.py -v
```

## Formato de entrada (3DM)

```json
{
  "W": ["w1", "w2"], "X": ["x1", "x2"], "Y": ["y1", "y2"],
  "M": [["w1","x1","y1"], ["w1","x2","y2"], ["w2","x2","y2"], ["w2","x1","y2"]]
}
```

## Formato de salida (PARTITION)

- `A`: lista de elementos `{nombre, terna, tam, tam_decimal, tam_binario_zonas}`.
  `terna` indica de qué terna procede cada `a_i` (`null` para `b1`, `b2`).
  `tam_decimal` permite leer tamaños grandes sin pérdida en lenguajes cuyo JSON
  no admite enteros de precisión arbitraria.
- `suma_total`, `objetivo_mitad`.
- `parametros`: `q`, `k`, `p`, orden de las zonas, `B`, `S`.
- Opcionales: `certificado` (con `--matching`) y `verificacion` (con `--verificar`).

## Ejemplos

| Fichero | Respuesta | Comentario |
| --- | --- | --- |
| `si_q2.json` | SÍ | ejemplo de la memoria |
| `no_q2.json` | NO | todos los elementos cubiertos, pero sin emparejamiento |
| `si_q3.json` | SÍ | q = 3, k = 7 |
| `no_cubierto.json` | NO | caso degenerado: y2 sin cubrir → instancia NO fija |

Los ficheros `*_partition.json` son las salidas generadas.
