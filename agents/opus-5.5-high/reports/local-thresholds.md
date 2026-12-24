# R6134 se sostiene en lo que importa: solo cambia una parte común a las tres fuerzas

Tarea `thresholds`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Comprueba R6134 con código propio.

Un «umbral» es el efecto a un lazo de toda la torre de estados pesados sobre cada 1/α. Δ_a/k_a es el umbral dividido por el nivel, y δ = (Δ/k)/(2π) su efecto en 1/α.

## 1. Resultado

| | R6134 | aquí | diferencia | veredicto (criterio de abajo) |
|---|---:|---:|---:|---|
| Δ/k color | −7,030 | **−7,0114** | 0,0186 | corregido |
| Δ/k débil | −6,432 | **−6,4133** | 0,0185 | corregido |
| Δ/k hipercarga | −7,330 | **−7,3117** | 0,0185 | corregido |
| δ₃ − δ₂ | −0,095197 | **−0,095191** | 6·10⁻⁶ | confirmado |
| δ₁ − δ₂ | −0,14299 | **−0,142986** | 4·10⁻⁶ | confirmado |
| N = 1 y θ³ iguales para las tres | sí | sí, a 10⁻¹⁰ | – | confirmado |

1. **Las diferencias entre las fuerzas son correctas.** Son lo único que usa R6135.
2. **Los tres totales están desplazados en 0,0186 por igual.** Es un error de integración de R6134, no del modelo. Está localizado (sección 3). En 1/α vale 0,003 y se absorbe en g.
3. **R6135 no cambia:** α₃(M_Z) = 0,0987–0,1051. La predicción sigue fallando.
4. **S5c no tiene bosones de gauge ocultos a la vista:** 36 vectores sin masa = 14 neutros + 22 cargados.

## Criterio de aceptación (escrito antes de calcular)

R6134 afirma Δ_a/k_a = −7,030; −6,432; −7,330 (color, débil, hipercarga), y δ₃ − δ₂ = −0,095 en 1/α, con δ = (Δ/k)/(2π).

**Primero deben cumplirse los controles. Si falla uno, no hay veredicto.**

1. Z₃ con encaje estándar (hep-th/9205070): b y Δ del artículo, dentro de la precisión que imprime.
2. Toro (2, 2) (hep-th/9303017): integral numérica contra la fórmula cerrada, error ≤ 10⁻⁶.
3. S5c: la parte sin masa de B_a da los b_a del espectro conocido, error ≤ 10⁻⁶.
4. S5c: B_a(τ) invariante modular en cada una de las tres familias de sectores, error ≤ 10⁻⁸ relativo.
5. Mi integral, estable a 10⁻⁴ al cambiar la malla.

**Después, el veredicto sobre R6134:**

| qué | confirmado | corregido (el número cambia, la lectura no) | refutado |
|---|---|---|---|
| cada Δ_a/k_a | diferencia ≤ 0,002 | de 0,002 a 0,05 | > 0,05 |
| δ₃ − δ₂ y δ₁ − δ₂ | ≤ 0,001 | de 0,001 a 0,01 | > 0,01, u otro signo |
| N = 1 y θ³ dan lo mismo a las tres | diferencias de Δ/k ≤ 10⁻⁵ | – | > 10⁻³ |
| Δ/k de cada familia de sectores | ≤ 0,002 | de 0,002 a 0,05 | > 0,05 |

Entre 10⁻⁵ y 10⁻³ en la tercera fila: sin veredicto hasta afinar la malla.
Un cambio que toque a las tres fuerzas por igual se cuenta aparte: se absorbe en g y no afecta a R6135.

**Reglas.** El código sale de la definición del modelo (red, giro, desplazamiento) guardada en `data/s5c_check_definition.json`. No importo `e6_thresholds_s5c.py`, y no lo abro hasta guardar mis números. Ya he leído `reports/thresholds-s5c.md`, así que conozco los valores que busco: la comprobación es independiente en el código, no a ciegas.

## 2. El cálculo

**El modelo.** Una red par unimodular de signatura (22, 6). Queda partida en D₄ + E₈(2) + A₂ a la izquierda, otra E₈(2), llamada N, que el giro invierte, y D₄ + A₂ a la derecha. Las unen 3072 clases. Se divide por un giro de orden 6 (invertir N más un desplazamiento h) y por el desplazamiento δ de S5c, de orden 2. El código comprueba todo esto a partir de la definición guardada. Así cada sector es una suma finita de productos de funciones theta de una dimensión.

**La integral.** Por encima de τ₂ = 1 uso módulos distintos para izquierda y derecha. El promedio en τ₁ no cambia y desaparecen los términos enormes que se cancelan. No hace falta ajustar la cola.

| familia | b/k | Δ/k (color, débil, Y, SU(3) oculto) |
|---|---|---|
| N = 1, 24 sectores | 3; oculto −3,5 | −3,235674 las tres; −4,255305 |
| θ³, 3 sectores | 6; oculto −2 | −3,637610 las tres; −4,181620 |
| θ², 8 sectores | 0,5; 2,5; 1,7; −2,5 | −0,138157; +0,459944; −0,438464; −1,035308 |
| total | 9,5; 11,5; 10,7; −8 | −7,011441; −6,413340; −7,311748; −9,472232 |

### Controles

| control | exigido | obtenido |
|---|---|---|
| Z₃ con encaje estándar (hep-th/9205070) | b₃ = b₆ = 72, b₈ = −90, B₃ = B₆, Δ₃ − Δ₈ ≈ 11 | 72, 72, −90; iguales; 11,0162 |
| toro (2, 2), fórmula cerrada con su constante, tres puntos | error ≤ 10⁻⁶ | 2·10⁻¹⁵ |
| b_a contra los campos sin masa guardados | error ≤ 10⁻⁶ | 2·10⁻¹⁰ |
| invariancia modular por familia, cuatro fuerzas, cuatro puntos | error ≤ 10⁻⁸ | ≤ 1,2·10⁻¹² |
| dos mallas y dos cortes | ≤ 10⁻⁴ | 5·10⁻¹² |

## 3. De dónde sale el 0,0186

Abrí el código de R6134 después de guardar mis números de color y débil (8ceaa5a5). Su función `fixed` corta en τ₂ = 3 y hace dos aproximaciones por encima:

* sustituye la cola por una sola exponencial, ajustada en tres alturas. Por eso obtiene b/k = 3,0002 en lugar de 3;
* toma como «parte neutra sin masa» su valor en τ₂ = 3, que aún contiene estados pesados: 38,77 en lugar de 38.

He aplicado esa receta a mis propios promedios: da −0,0181 de más en N = 1 y −0,0002 en θ³. La diferencia observada es −0,0181 y −0,0002. Queda −0,0001 en θ², dentro del error de malla que declara R6134. **La causa explica toda la diferencia.** El error es el mismo para las tres fuerzas porque las tres tienen la misma función B en esas familias.

Al SU(3) oculto le afecta igual: −9,472 en lugar de −9,49. La diferencia oculto − débil, que usan los cálculos del condensado, cambia solo 0,0002.

## 4. Los vectores sin masa

Se pedía saber si S5c tiene bosones neutros fuera de los 14 de Cartan, como el modelo golay. **No.**

* Un bosón así necesitaría un vector de norma 2 en N. N = E₈(2) tiene norma mínima 4.
* Los osciladores de N cambian de signo y se eliminan.
* Los sectores torcidos no tienen vectores: el momento H interno no puede ser cero.

El recuento numérico, con la función `s5c_check_spectrum.py` de `s5c-check`, da 14 neutros y 22 cargados. El argumento es mío; ese recuento no es código nuevo. *symbolic y numerical.* Al empezar no había respuesta de la otra sesión en el issue compartido.

## 5. Qué significa para R6135

He repetido solo la comparación, con las funciones existentes de `e6_high_scale.py` y sin tocar nada más. No he comprobado de nuevo esa evolución a dos lazos.

| variante | α₃(M_Z) | m_S (GeV) | falta en 1/α₃ |
|---|---:|---:|---:|
| una sola masa | 0,0995 | 9,2·10⁸ | −1,57 |
| sobrantes 3 veces más ligeros | 0,0987 | 1,7·10⁹ | −1,66 |
| sobrantes 3 veces más pesados | 0,1004 | 5,1·10⁸ | −1,48 |
| sobrantes iguales en M_s | 0,1034 | 1,1·10⁹ | −1,20 |
| lo mismo, con gauginos | 0,1051 | 1,1·10⁹ | −1,04 |
| medido | 0,118 | | 0 |

**R6135 sigue en pie:** 0,099–0,105, y falta entre 1,0 y 1,7. Su valor depende además del contenido ligero de V, que no es un vacío (R6154). Este trabajo no lo cambia.

**R6136** parte del mismo punto racional, que queda confirmado en las diferencias. No he comprobado los umbrales al mover el toro.

## 6. Estado

| afirmación | estado |
|---|---|
| Δ_a/k_a y las diferencias | numerical, código propio |
| N = 1 y θ³ dan lo mismo a las tres | numerical, 10⁻¹⁰; sin demostración |
| causa del 0,0186 | numerical |
| ningún vector neutro de más | symbolic |
| α₃ = 0,099–0,105 | numerical, dadas las hipótesis de R6131 |

## 7. Límites

* Solo el punto racional y a un lazo. No incluye los términos universales que discuten Kaplunovsky y Louis.
* La definición del modelo, los campos que fijan la dirección de Y y las raíces vienen de datos del repositorio. Si la definición fuera errónea, los dos cálculos fallarían juntos. En contra: niveles 2, 2 y 10/3 exactos, invariancia modular y b correctos.
* Conocía los valores de R6134 antes de empezar. La comprobación es independiente en el código, no a ciegas.
* No he ejecutado pytest.

## 8. Títulos propuestos

* **R6380** *S5c thresholds at the rational point recomputed with an independent partition function: Delta_a/k_a = -7.0114, -6.4133, -7.3117 for colour, weak and hypercharge and -9.4722 for the hidden SU(3). The differences of R6134 are confirmed (delta_3 - delta_2 = -0.09519, delta_1 - delta_2 = -0.14299); its totals are too low by 0.0186, the same for all, from the extrapolation above tau_2 = 3. R6135 is unchanged.* (`numerical`)
* **R6381** *S5c has 36 massless vectors, 14 neutral and 22 charged: no neutral gauge boson beyond the Cartan ones, because the lattice reversed by the twist is E8(2), with minimum norm 4, and the twisted sectors have no massless vector.* (`symbolic`)

Propongo que R6134 siga `active`, con los tres totales corregidos en el título.

## 9. Reproducir y siguiente paso

    python agents/opus-5.5-high/scripts/local_thresholds_controls.py       # 1 minuto
    python agents/opus-5.5-high/scripts/local_thresholds.py --save         # 80 minutos con la máquina cargada
    python agents/opus-5.5-high/scripts/local_thresholds_tail.py           # 2 minutos

Datos: [`local_thresholds.json`](../data/local_thresholds.json). Literatura abierta: hep-th/9205070, hep-th/9205068, hep-th/9303017.

**Siguiente paso exacto:** quien integre, corregir `fixed` en `e6_thresholds_s5c.py` (cola exacta con τ₂ separado, como en `integrate`) y los totales en R6134, la nota y su prueba. Si se vuelve a usar R6136, comprobar con este código un punto con el toro movido.
