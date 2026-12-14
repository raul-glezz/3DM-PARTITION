"""Pruebas: para instancias 3DM aleatorias, la respuesta de 3DM coincide con la de PARTITION."""
import random
import unittest
from reduccion import reducir, resolver_3dm, resolver_partition, certificado_particion, leer_3dm, validar_matching, InstanciaInvalida


def aleatoria(q, k, rng):
    W = [f"w{i}" for i in range(1, q + 1)]
    X = [f"x{i}" for i in range(1, q + 1)]
    Y = [f"y{i}" for i in range(1, q + 1)]
    todas = [(w, x, y) for w in W for x in X for y in Y]
    return W, X, Y, rng.sample(todas, min(k, len(todas)))


class TestReduccion(unittest.TestCase):
    def test_equivalencia_aleatoria(self):
        rng = random.Random(2026)
        si = no = 0
        for _ in range(400):
            q = rng.randint(1, 3)
            k = rng.randint(1, 3 * q + 2)
            W, X, Y, M = aleatoria(q, k, rng)
            inst = reducir(W, X, Y, M)
            tams = [e["tam"] for e in inst["A"]]
            self.assertTrue(all(t > 0 for t in tams))
            r3 = resolver_3dm(W, X, Y, M) is not None
            rp = resolver_partition(tams) is not None
            self.assertEqual(r3, rp, (W, X, Y, M))
            si += r3; no += not r3
        self.assertGreater(si, 20); self.assertGreater(no, 20)

    def test_certificado(self):
        rng = random.Random(7)
        for _ in range(200):
            q = rng.randint(1, 4)
            W, X, Y, M = aleatoria(q, rng.randint(q, 4 * q), rng)
            m = resolver_3dm(W, X, Y, M)
            if m:
                inst = reducir(W, X, Y, M)
                self.assertTrue(certificado_particion(inst, m)["es_particion_valida"])

    def test_sin_acarreos(self):
        # Ninguna zona puede desbordar: k < 2^p
        W, X, Y, M = aleatoria(2, 8, random.Random(1))
        inst = reducir(W, X, Y, M)
        self.assertLess(inst["parametros"]["k"], 2 ** inst["parametros"]["p"])

    def test_validacion(self):
        with self.assertRaises(InstanciaInvalida):
            leer_3dm({"W": ["a"], "X": ["a"], "Y": ["c"], "M": []})
        with self.assertRaises(InstanciaInvalida):
            leer_3dm({"W": ["a"], "X": ["b"], "Y": ["c"], "M": [["a", "c", "b"]]})

    def test_certificado_q0(self):
        inst = reducir([], [], [], [])
        self.assertTrue(certificado_particion(inst, [])["es_particion_valida"])

    def test_matching_invalido(self):
        M = [("a", "b", "c")]
        validar_matching([["a", "b", "c"]], 1, M)
        for malo in ([], [["a", "b", "z"]], [["a", "b", "c"], ["z", "z", "z"]], [1], {}):
            with self.assertRaises(InstanciaInvalida):
                validar_matching(malo, 1, M)

    def test_entrada_mal_formada(self):
        base = {"W": ["a"], "X": ["b"], "Y": ["c"], "M": []}
        for datos in ([], {**base, "M": [1]}, {**base, "W": "a"}, {**base, "X": [["b"]]}):
            with self.assertRaises(InstanciaInvalida):
                leer_3dm(datos)


if __name__ == "__main__":
    unittest.main()
