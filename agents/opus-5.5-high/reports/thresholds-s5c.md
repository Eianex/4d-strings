# Umbrales de la cuerda de S5c: el signo ayuda, el tamaño no

Tarea `thresholds-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`high-scale-susy.md`](high-scale-susy.md). Método, signos y comparación se fijaron y se guardaron antes de calcular (commit 6eedd729).

Un «umbral» es el efecto, a un lazo, de toda la torre de estados pesados de la cuerda sobre cada 1/α. δ₁, δ₂ y δ₃ son esos efectos en 1/α₁, 1/α₂ y 1/α₃. m_S es la masa común de las superpartículas y los sobrantes. z son los módulos del toro del plano 3; z = 0 es el punto racional.

> **Corrección (24 de diciembre).** Los totales de la primera versión, −7,030; −6,432; −7,330, tenían un error común de 0,0186. La función `fixed` sustituía la parte de la integral por encima de τ₂ = 3 por una sola exponencial. Lo encontró [`local-thresholds.md`](local-thresholds.md) con código propio. Ahora `fixed` suma cada nivel con su exponencial y da −3,235674 y −3,637610, iguales a los del cálculo independiente en 8 decimales. Las diferencias entre fuerzas no cambian, y con ellas tampoco α₃ ni ninguna conclusión. Las tablas de abajo ya llevan los números corregidos.

## 1. Resultado

1. **En el punto racional, sin ningún número libre, δ₃ − δ₂ = −0,095 y δ₁ − δ₂ = −0,143.** El signo de δ₃ es el bueno. Hacían falta entre −1,2 y −1,8: **es de 12 a 19 veces demasiado pequeño.**
2. **α₃(M_Z) sube solo de 0,097–0,103 a 0,099–0,105.** Se mide 0,118. Faltan todavía de 1,0 a 1,7 unidades de 1/α₃. *La predicción de S5c sigue fallando.*
3. **Color, débil e hipercarga reciben exactamente lo mismo de los sectores N = 1 y de θ³.** Toda la diferencia viene de θ², el sector que ve el toro del plano 3.
4. **Al mover el toro, α₃ se puede llevar a 0,118.** Hay dos formas:
   * **z pequeño (|z| ≈ 0,1):** α₃ = 0,106–0,120. Pero g_st baja y el top con los vevs de V se queda en 80–117 GeV en los casos que he probado.
   * **toro grande en una dirección concreta:** con un área unas 5 veces mayor sale α₃ = 0,118, con m_S ≈ 1,5·10⁹ GeV y m_t ≈ 160 GeV.
5. **Eso es un ajuste, no una predicción.** Con el área son cinco números para cinco datos, más la elección de la dirección. Otras direcciones empeoran α₃.
6. **Con superpartículas a 1 TeV el umbral empeora el ajuste:** α₃ pasa de 0,121 a 0,124 (un lazo) y de 0,131 a 0,134 (dos).

## 2. Convenciones

* Kaplunovsky (hep-th/9205070 y su errata hep-th/9205068), en DR-barra:
  16π²/g_a²(μ) = k_a 16π²/g² + b_a ln(M_s²/μ²) + Δ_a, con Δ_a = ∫_F d²τ/τ₂ (B_a − b_a) y M_s = 5,27·10¹⁷ g GeV.
* b_a = −11/3 V + 2/3 F + 1/3 S. Es negativo para el color del Modelo Estándar.
* Niveles (2, 2, 10/3). Con α₁ = (5/3) α_Y, **δ_i = (Δ_i/k_i)/(2π)**. Un δ₃ − δ₂ negativo baja 1/α₃ en M_s y sube α₃(M_Z).
* La parte común a las tres fuerzas se absorbe en g, como en Kaplunovsky.

## 3. El cálculo

S5c es un orbifold Z₆ de una red. La función de partición tiene 35 sectores que contribuyen, en tres familias:

| familia | sectores | b/k común | Δ/k (color, débil, Y) |
|---|---:|---:|---|
| N = 1 | 24 | 3 | −3,236 las tres |
| θ³ (N = 2, plano 2 fijo) | 3 | 6 | −3,638 las tres |
| θ² (N = 2, plano 3 fijo) | 8 | 0,5; 2,5; 1,7 | −0,138; +0,460; −0,439 |
| **total** | | **9,5; 11,5; 10,7** | **−7,011; −6,413; −7,312** |

* **θ³ no depende de los módulos.** Ningún módulo sobrevive en el plano 2. Solo θ² depende de z.
* La parte común en el punto racional es δ ≈ −1,1. Solo cambia el valor de g a nivel árbol. No incluye los términos gravitatorios universales que discuten Kaplunovsky y Louis.
* El SU(3) oculto recibe −9,472 (Δ/k), distinto de las otras tres.

### Comprobaciones

| prueba | resultado |
|---|---|
| b_a del término constante contra el espectro sin masa | 9,5, 11,5 y 10,7 en los dos |
| lo mismo en el lugar del Higgs ligero (diferencias) | 1,5 y 3,3 en los dos |
| invariancia modular, N = 1 y θ³, cada fuerza por separado | error ≤ 5·10⁻¹² |
| invariancia modular, θ², diferencias | error 5·10⁻⁶ |
| Z₃ con encaje estándar: b₃ − b₈ y Δ₃ − Δ₈ | 162 y 11,016; Kaplunovsky da 162 y ≈ 11 |
| el mismo modelo: B₃ = B₆ | sí |
| toro (2, 2), fórmula de Dixon, Kaplunovsky y Louis | igual en tres puntos, 10⁻¹³ |
| tres mallas de integración, punto racional | iguales a 10⁻⁴ |
| dos mallas, área × 5 | iguales a 10⁻³ |

El control Z₃ y el del toro fijan también **el signo**.

## 4. Comparación en el punto racional

m_S sale de α₁ = α₂. Todo lo demás es como en `high-scale-susy`.

| variante | α₃ sin umbral | α₃ con umbral | m_S (GeV) | falta en 1/α₃ |
|---|---:|---:|---:|---:|
| una sola masa | 0,0980 | **0,0995** | 9,2·10⁸ | −1,57 |
| sobrantes 3 veces más ligeros | 0,0971 | 0,0987 | 1,7·10⁹ | −1,66 |
| sobrantes 3 veces más pesados | 0,0988 | 0,1004 | 5,1·10⁸ | −1,48 |
| sobrantes iguales en M_s | 0,1017 | **0,1034** | 1,1·10⁹ | −1,20 |
| lo mismo, con gauginos | 0,1034 | 0,1051 | 1,1·10⁹ | −1,04 |
| medido | | **0,118** | | 0 |

**Superpartículas ligeras**, con la masa M de los sobrantes ajustada:

| | lazos | α₃ sin umbral | α₃ con umbral | M (GeV) |
|---|---:|---:|---:|---:|
| 1 TeV | 1 | 0,121 | 0,124 | 6,2·10¹² |
| 1 TeV | 2 | 0,131 | 0,134 | 5,5·10¹³ |
| 10 TeV | 1 | 0,116 | 0,118 | 8,6·10¹¹ |
| 10 TeV | 2 | 0,124 | 0,127 | 8,0·10¹² |

El 0,118 de 10 TeV a un lazo no es un acierto: a dos lazos se va a 0,127.

**El top.** Con el umbral, los vevs de V y tan β ajustado a m_h sale m_t = 174 GeV (sobrantes iguales en M_s), frente a 172,6 medido. Antes daba 181. El error de la métrica con vevs, ±20 % de y_t, es mayor que ese cambio.

## 5. Con los módulos

### 5.1. z pequeño

Doce direcciones al azar en el lugar del Higgs ligero: seis genéricas y seis con la condición F de V, ℓ·z = 0.

| \|z\| | δ₁ − δ₂ | δ₃ − δ₂ | α₃, una masa | α₃, sobrantes iguales en M_s | m_S (GeV) |
|---|---|---|---|---|---|
| 0,1 | −2,7 a −1,6 | −0,67 a −0,10 | 0,106–0,116 | 0,110–0,120 | 1–7·10¹⁰ |
| 0,2 | −2,1 a −1,1 | −0,59 a +0,03 | 0,103–0,111 | 0,107–0,116 | 4–28·10⁹ |
| 0,3 | −1,8 a −0,7 | −0,57 a +0,14 | 0,100–0,109 | 0,104–0,114 | 2–16·10⁹ |

* **No es un efecto de la torre.** Son los logaritmos de los estados que z hace pesar: dos pares Q + Q̄, tres D + D̄ y dos de dobletes. Pesan algo menos que M_s y mueven sobre todo α₁.
* **Cuesta el top.** g_st baja a 1,2–1,35, y y_t va con g_st³. En tres puntos de la tabla, con los vevs de V, m_t = 117, 95 y 80 GeV. El de α₃ = 0,118 da 95: harían falta vevs 2,8 veces mayores, por encima de toda la muestra de `top-s5c`.
* **Y roza el Higgs.** Por encima de unos 3·10¹⁰ GeV no hay tan β que dé m_h con los valores centrales.

### 5.2. Toro grande

Sí hay direcciones donde las diferencias crecen, en proporción al área A (A = 1 es el punto racional). He clasificado 240 planos nulos de la red, los de vectores cortos. Dan nueve casos. x es A/6,93 o A/13,86, según el plano.

| (δ₁ − δ₂, δ₃ − δ₂) para A grande | efecto en α₃ | α₃ con A = 8 (una masa) |
|---|---|---:|
| **(0, −3x)** | **sube** | 0,134 |
| (−0,4x, −x) | sube | 0,108 |
| (+1,6x, −2x) | sube | 0,117 |
| (0, 0), dos casos | casi nada | 0,096 y 0,105 |
| (±1,2x, 0), dos casos | cambia sobre todo m_S | 0,091 y 0,101 |
| (+0,4x, +x) y (+2,8x, +x) | baja | 0,095 y 0,092 |

**La primera dirección mueve α₃ y no hace crecer α₁ − α₂.** Es lo que pedía `high-scale-susy`. Con sus logaritmos:

| A | δ₁ − δ₂ | δ₃ − δ₂ | m_S (GeV) | α₃, una masa | α₃, sobrantes iguales |
|---:|---:|---:|---:|---:|---:|
| 2 | −0,60 | −0,36 | 1,9–2,3·10⁹ | 0,104 | 0,108 |
| 4 | −0,37 | −0,96 | 1,3–1,6·10⁹ | 0,110 | 0,115 |
| 5 | −0,39 | −1,34 | 1,4–1,6·10⁹ | 0,115 | 0,120 |
| 6 | −0,43 | −1,72 | 1,5–1,7·10⁹ | 0,121 | 0,126 |
| 8 | −0,50 | −2,52 | 1,7–2,0·10⁹ | 0,134 | 0,141 |

* **α₃ = 0,118 pide A ≈ 4,6 a 5,5.** Un error del 10 % en A mueve α₃ unas 0,003.
* El toro no es enorme: su primer estado pesa 0,6/√α′, por encima de M_s. En A = 5, la suma de lo común y lo específico es δ₃ = −1,2 y δ₂ = +0,15, frente a 1/α ≈ 10. El desarrollo aguanta.
* m_t = 159–161 GeV con los vevs de V, usando el coeficiente del punto racional. Ese coeficiente no está calculado a esta distancia, |z| ≈ 0,8.
* **Nada fija A.** Tampoco he comprobado que esta dirección cumpla ℓ·z = 0 ni que el charm sea pequeño en ella.

### 5.3. La cuenta

| | datos | ajustados | se predice |
|---|---:|---|---|
| punto racional | 5 | m_S, g_st, tan β, \|s s′\| | α₃, y **falla** |
| con A libre | 5 | los cuatro y A, más elegir la dirección | nada |
| con z libre | 5 | los cuatro y hasta seis números reales | nada |

Con superpartículas a 1 TeV y módulos, casi todas las direcciones empeoran α₃. Solo las que lo bajan ayudan: por ejemplo 0,115 a dos lazos con A = 16. También es un ajuste.

## 6. Los vevs de V, aparte

No es parte de la cuerda. V da masa a los siete pares D–dᶜ y a los siete H_u–L, con coeficientes que no conozco. He sacado 40 casos al azar, a un lazo y con el umbral del punto racional.

| | percentil 16 | mediana | percentil 84 |
|---|---:|---:|---:|
| efecto en 1/α₃ − 1/α₂ | −0,28 | +0,14 | +0,61 |
| α₃(M_Z), sobrantes iguales en M_s | 0,100 | 0,105 | 0,112 |

**Esta incertidumbre es de tres a seis veces mayor que el umbral del punto racional.** Para hacer firme la predicción importa más calcular esas masas que afinar el umbral. No sumo este efecto al de z: algunos pares son los mismos y se contarían dos veces.

## 7. Qué cambia sin supersimetría (para P2)

* **La fórmula sigue valiendo** si no hay taquiones. Kaplunovsky lo dice expresamente.
* El término Q²/12 ya no se cancela. Hay que usar 2 str Q²(1/12 − χ²) completo, que es la derivada de la función de los fermiones del espacio-tiempo en su artículo.
* El sector N = 4 deja de anularse cuando se combina con el giro h que rompe la supersimetría. Hay que sumar los sectores con h.
* La parte derecha deja de ser constante en los sectores N = 2. El truco de una función K independiente del módulo sirve, pero K depende también de q̄, y la cola de la integral pide más coeficientes.
* **Hay que restar algo más:** con energía del vacío distinta de cero hay una fuente para el dilatón. Espero que su efecto sea proporcional a k_a. Entonces no toca las diferencias, pero la parte común no tiene sentido sin mover el vacío. *heuristic.*
* La igualdad de las tres fuerzas en N = 1 y θ³ no está garantizada. Cerca de un taquión, su logaritmo domina.

## 8. Límites

* Un lazo de cuerda y dos lazos de campo por debajo. El efecto de los módulos sobre la masa de los sobrantes no está incluido.
* Las tres direcciones que suben α₃ salen de una lista de vectores cortos. No demuestro que la lista sea completa.
* z y A se mueven con el Higgs, el color y la débil sin masa. El potencial no fija ninguno de los dos.
* La orientación de ℓ respecto a mi marco derecho no está comprobada. En un punto de prueba, z y su conjugado dan Δ iguales al 1–3 %, así que afecta poco a estas tablas.
* En las direcciones (−0,4x, −x), (+1,6x, −2x), (−1,2x, 0) y (+2,8x, +x) sobrevive un contenido sin masa distinto del genérico; lo he tratado como si pesara M_s.
* V sigue sin ser un vacío realista: el charm y los neutrinos no cambian con esto.
* No he ejecutado pytest.

## 9. Estado

| afirmación | estado |
|---|---|
| Δ_a en el punto racional | numerical, con dos casos conocidos reproducidos |
| igualdad de las tres fuerzas en N = 1 y θ³ | numerical, precisión de máquina |
| α₃ = 0,099–0,105 sin módulos | numerical, dadas las hipótesis de R6128 |
| crecimiento lineal con A y sus coeficientes | numerical |
| α₃ = 0,118 con A ≈ 5 | ajustado |
| m_t con umbrales | heuristic |
| efecto de los pares de V | heuristic, coeficientes al azar |
| sección 7 | heuristic, salvo la validez de la fórmula (literature) |

## 10. Títulos propuestos

* *S5c, one-loop string thresholds from the exact partition function at the rational point: Delta_a/k_a = -7.011, -6.413, -7.312 for colour, weak and hypercharge. The N = 1 and theta^3 sectors give the same to the three; only theta^2 separates them. The shift of 1/alpha_3 - 1/alpha_2 is -0.095, twelve to nineteen times too small.* (`numerical`)
* *S5c with superpartners and exotics at one scale and string thresholds without free moduli: alpha_3(M_Z) = 0.099-0.105, against 0.118; the prediction still fails.* (`numerical`)
* *S5c, thresholds along the plane-3 torus: in one of nine large-area limits 1/alpha_3 falls linearly with no linear change of 1/alpha_1 - 1/alpha_2; an area about 5 times the rational one gives alpha_3 = 0.118. It is a fit: other limits have the opposite sign.* (`numerical`)

## 11. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_thresholds_s5c.py ORB5 FIELDS LOCUS CACHEDIR --save

Tarda una hora con la máquina cargada. Son las cachés de `e6_model_s5.py`; LOCUS es la que `e6_top_s5c.py` llama HAM. Script: [`e6_thresholds_s5c.py`](../scripts/e6_thresholds_s5c.py). Datos: [`e6_thresholds_s5c.json`](../data/e6_thresholds_s5c.json). La fila A = 5, la comparación con malla fina en ese punto y los valores de m_t salieron de código auxiliar con las mismas funciones.

Literatura abierta: hep-th/9205070, hep-th/9205068, hep-th/9303017 (fórmula del toro con su constante), hep-th/9502077 (parte universal).

**Siguiente paso exacto:** en la dirección (0, −3x) con A ≈ 5, comprobar ℓ·z = 0 y calcular y_t y y_c con la suma de red de `e6_charm_s5c.py`. Si el top aguanta y el charm baja, el área deja de ser un número que solo sirve para α₃. Si no, la dirección queda descartada.
