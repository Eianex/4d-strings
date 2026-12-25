# Vacíos guardados, revisados con 34 cifras; y el contenido 28 otra vez

Tarea `vacua-recheck`, `opus-5.5-high` (Opus 5.6), 25 de diciembre de 2026. IDs propuestos R7530-R7539. En curso.

---

# Criterios, escritos antes de calcular

**Palabras.** «Vev»: valor de un campo en el vacío, en unidades de 1/√α′. F y D: las ecuaciones que un vacío con supersimetría debe cumplir. V = Σ|F|² + ΣD²/2. «Sorteo»: los coeficientes desconocidos de W, al azar y fijos por la semilla.
«Residuo relativo» de una ecuación F: |suma de sus términos| / suma de |términos|. Vale 1 si un término queda solo, por pequeño que sea, así que ve lo que V no ve.

## Parte 1. Vacíos guardados

**Lista.** Contenido 28: los siete de `a2cubed_28_joint_vacua.json`, `vacuum_degree6_24of25` (los sorteos de grado 7 a 9 que salen de él en `a2cubed_28_tuned.json`; el punto de grado 6 no guarda sus vevs) y las ramas 4, 8 y 13.
B565D9970A05: los cinco. C14C91A0588D: los cinco de grado 7 y los dos de grado 8. B8CDD4279DA2: 20 de los 316, los de menor coste que rompan todas las cargas primero y el resto al azar con semilla fija, si se pueden reproducir; si no, los guardados. 551D40AD725A: el de R7326.

**Reproducir primero.** Con la semilla guardada, V en doble precisión tiene que salir como la guardada (factor 10) antes de afinar. Si no, se dice «no reproducible» y no se juzga.

**Afinar.** Newton con 113 bits y los coeficientes hechos invariantes bajo el SU(2) oculto (`fine` y `sharp` de `551d-su3`), y después Newton en log v con cada ecuación dividida por el tamaño de sus términos.

| resultado | condición |
|---|---|
| **aguanta** | mismos campos encendidos, V < 10⁻⁵⁰, residuo relativo de toda ecuación F y D < 10⁻¹⁵, ningún |v| cambia más de 0,01 |
| **cambia** | hay un cero con esas cotas a menos de 0,05, pero con campos apagados o vevs movidos más de 0,01 |
| **cae** | no se encuentra un cero a menos de 0,05 |

«Cae» quiere decir «no afinado», no «no existe».

**Antes y después:** pares sin masa (valor singular < 10⁻¹², la cota de siempre), rangos de up, down y leptones (misma cota), peso del H_u del top en el H_u ligero, y μ. Medianas de 6 sorteos de masas. Un enunciado publicado **cambia** si cambia alguno de los cuatro primeros, si el peso cruza 0,9 o 0,3, o si μ cambia más de un factor 10.

## Parte 2. Contenido 28 con lo que ahora sabemos

**Coeficientes.** Cúbicos y cuárticos exactos, ceros incluidos; quintos los guardados; el resto al azar, módulo 0,5 a 2,5 por g^(n−3) con g = 1,12, cinco sorteos. En todas las tablas (W, masas, Yukawas) la regla W → −W: término prohibido fuera, y términos intercambiados ligados por su fase.

**Inicios.** Los de la parte 1 que aguanten o cambien, y sus conjuntos de vevs. **Vacío:** V < 10⁻⁵⁰ y residuo relativo < 10⁻¹⁵, rango 11, |v| ≤ 0,6.
**Continuación** de grado 6 a 9, sin cambiar los coeficientes de abajo. Converge si el último cambio de |v| es ≤ 0,02.
**Paseo** corto por las direcciones planas, nota: pares sin masa, fuerzas y H_u ligero del top. Cada mejor punto se afina antes de contarlo.

**Veredicto.**
* **vivo:** en 3 de 5 sorteos hay un vacío afinado a grado 9 con los 25 pares con masa, peso del top ≥ 0,9, μ ≤ 10¹² GeV, rangos (3, 3, 3) y fuerzas a ≤ 1,5 sin elegir ninguna masa.
* **abierto:** en al menos un sorteo hay un vacío afinado a grado 8 o 9 con los 25 pares, el top y rango 3, y fuerzas a ≤ 5.
* **apartado:** lo demás. «No encontrado» no es «imposible».

**Parte 3.** Los doce puntos de `a2cubed-28-joint`, con sus umbrales, del mejor vacío nuevo contra el viejo (y el viejo afinado).
