# S5c con las superpartículas a gran escala: las tres fuerzas, el Higgs y el top a la vez

Tarea `high-scale-susy`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`charm-s5c.md`](charm-s5c.md) y [`top-s5c.md`](top-s5c.md).

m_S es la masa común de las superpartículas y de los sobrantes de S5c (dos octetes, dos tripletes débiles y el par (3,2)). Por debajo solo queda el Modelo Estándar. M_s = 5,27·10¹⁷ g_st GeV es la escala de la cuerda, y 1/√α′ = 1,22·10¹⁸ g_st GeV.

## 1. Resultado

1. **No hay solución común sin ayuda, pero falta una sola cosa.** Con todo a la misma escala, α₁ y α₂ se encuentran si m_S ≈ 0,4–1,3·10⁹ GeV y g_st ≈ 1,65. Entonces α₃(M_Z) sale **0,097–0,103**, y se mide 0,118. A la escala de la cuerda, el color falla un 13–21 %.
2. **m_h y m_t sí encajan en esa misma escala.** m_h pide tan β = 1,41–1,53. El modelo da un argumento para tan β = 1,2–1,6 (hasta 2,3 con gauginos pesados). El top pide α′|s s′| = 0,039–0,046, y V tiene 0,051.
3. **La cuenta de números.** Hay cinco datos: tres acoplos, m_t y m_h. Ajusto cuatro: m_S, g_st, tan β y |s s′|. Queda una predicción, α₃, y **falla**. Con un quinto número, por ejemplo un umbral de la cuerda que baje 1/α₃ de 1,2 a 1,8 unidades, encaja todo, pero ya no se predice nada.
4. **10¹² GeV no funciona.** Ahí el fallo pasa a α₁: 4,4 unidades de 24, un 19 %. Además el Higgs pediría un cuártico negativo con los valores centrales.
5. **Separar las masas ayuda poco.** Con factores libres de 1/3 a 3 en cada masa, aciertan α₃ al ±0,002 **2 de 300** sorteos. Los dos llevan los tripletes ligeros y los octetes y el par pesados.
6. **R6121 se confirma** con otro cálculo: 1,976 ± 0,009 frente a 1,983.
7. **Problema nuevo: los neutrinos.** En V, dos de los cuatro dobletes tipo leptón tienen un acoplo sin vevs con el Higgs y un neutrino derecho sin masa. Con masas de 10⁹ GeV para esos neutrinos, los ligeros pesarían del orden de keV. Es demasiado.

V sigue sin ser un vacío realista. Su choque con el charm, hallado en `charm-s5c`, sigue ahí.

## 2. Las tres fuerzas

### 2.1. Todo a m_S, sin ajustar nada

La tabla da lo que falta en M_s, en unidades de 1/α, a dos lazos. Encajar sería 0 y 0.

| m_S (GeV) | g_st | 1/α₁ − 1/α₂ | 1/α₃ − 1/α₂ |
|---|---:|---:|---:|
| 10⁹ | 1,62 | −0,2 | −1,6 |
| 10¹⁰ | 1,32 | −1,6 | −1,1 |
| 10¹¹ | 1,15 | −3,0 | −0,7 |
| 10¹² | 1,03 | −4,4 | −0,3 |
| 10¹³ | 0,95 | −5,8 | +0,1 |

* **Con m_S subiendo se arregla el color y se estropea la hipercarga.** Nunca se anulan los dos.
* Por debajo de unos 10⁸ GeV el acoplo se hace fuerte antes de llegar a M_s.

### 2.2. Variantes, a dos lazos

En cada una elijo m_S para que α₁ = α₂ y leo α₃.

| variante | m_S (GeV) | g_st | α₃(M_Z) |
|---|---:|---:|---:|
| una sola masa | 7,4·10⁸ | 1,68 | 0,098 |
| sobrantes 3 veces más ligeros | 1,3·10⁹ | 1,70 | 0,097 |
| sobrantes 3 veces más pesados | 4,1·10⁸ | 1,66 | 0,099 |
| **sobrantes iguales en M_s** | 8,8·10⁸ | 1,66 | **0,102** |
| lo mismo, con gauginos también | 9,1·10⁸ | 1,65 | **0,103** |
| gauginos y higgsinos a 0,1 m_S | 1,9·10⁹ | 1,58 | 0,100 |
| gauginos y higgsinos a 0,001 m_S | 1,3·10¹⁰ | 1,42 | 0,105 |
| tripletes 1/3; octetes y par, 3 | 4,0·10⁹ | 1,42 | 0,124 |
| medido | | | **0,118** |

* **Masas iguales en M_s no lo son en m_S.** Las interacciones suben los octetes a 1,20 y bajan los tripletes a 0,84 de la media. Va en la dirección buena y no introduce parámetros. No llega.
* **A un lazo α₃ sale 0,006 mayor.** Es la medida del error de la cuenta: menor que el fallo.
* **Sorteo.** 300 casos con los diez factores independientes entre 1/3 y 3. α₃ va de 0,087 a 0,109 (5 y 95 %). A ±0,01 llegan 21; a ±0,002, 2.

### 2.3. Split: gauginos y higgsinos en el TeV

`charm-s5c` ya encontró que así las fuerzas se unen, con los escalares a 3·10¹²–2·10¹³ GeV. **El Higgs lo descarta:** Giudice y Strumia acotan esa escala a unos 10⁸ GeV si m_h < 127 GeV. Además m_t se quedaba en 78–108 GeV.

### 2.4. Los pares D–dᶜ y H_u–L de V

He sacado sus masas de los órdenes de V con coeficientes al azar. Dos pares de cada clase quedan entre 10¹⁵ y 10¹⁶ GeV.

* Bajan las tres 1/α casi por igual, entre 1,4 y 3,5. **No arreglan α₃:** 0,099–0,102 de mediana.
* Suben g_st a 1,8–2,3, y m_t con los vevs de V a 195–199 GeV. En el caso extremo no hay solución para m_t.
* Con g_st por encima de 1,8 el cálculo a dos lazos pierde fiabilidad.

### 2.5. ¿De dónde saldría m_S?

El condensado del SU(3) oculto, con su par sin masa, da una m₃/₂ que baja muy rápido al subir m_S. Si pido m₃/₂ = m_S hay un solo punto:

| | m_S (GeV) | g_st | 1/α₁ − 1/α₂ | 1/α₃ − 1/α₂ | tan β para m_h | m_t con V |
|---|---:|---:|---:|---:|---:|---:|
| sin los pares de V | 2,1–3,0·10⁹ | 1,46–1,51 | −0,5 a −0,8 | −1,0 a −1,1 | 1,33–1,36 | 145–156 |
| con ellos | 5,4–7,6·10⁹ | 1,50–1,55 | −1,1 a −1,3 | −0,9 a −1,0 | 1,23–1,27 | 151–161 |

**Es la misma década que piden α₁ = α₂ y el Higgs**, y aquí m_S no se ajusta. Lo apunto como coincidencia prometedora: el potencial sigue sin mínimo, así que no hay un vacío con ese valor. *heuristic.*

## 3. El Higgs

La condición es λ(m_S) = (g₂² + 3/5 g₁²)/8 · cos²2β, con V = λ|H|⁴. Es la fórmula del encargo con otra normalización.

* **λ se anula en 3·10¹⁰ GeV** con m_t = 172,6 y α₃ = 0,118. Al mover los datos un poco (172,0 y 0,119; 173,2 y 0,117) va de 2·10¹² a 2·10⁹ GeV. Por encima no hay tan β que sirva.
* Con m_S = 4·10⁸, 9·10⁸, 1,3·10⁹ y 4·10⁹ GeV hacen falta tan β = 1,53, 1,45, 1,41 y 1,30. Con mezcla máxima de stops, 1,29, 1,20, 1,15 y ninguno.

**¿Favorece S5c un valor? Sí, cercano a 1.** El Higgs ligero sale de θ²e(δ) y θ⁴e(δ), con cargas opuestas. Son las dos mitades de un hipermultiplete N = 2 del plano 3 (R6115). Es la situación de Ibáñez, Marchesano, Regalado y Valenzuela: las dos masas son iguales y el estado sin masa es la mezcla a partes iguales, tan β = 1.

* No es la simetría de desplazamiento de Hebecker, Knochel y Weigand. Esa necesita un Higgs sin torcer.
* **El top desvía tan β al bajar de M_s a m_S.** Con masas blandas iguales en M_s sale 1,2–1,6, y 1,9–2,3 si los gauginos pesan como los escalares y μ = 0. Ibáñez y colaboradores obtienen 1,2–1,4.
* En el caso de referencia da **m_h = 123–131 GeV** sin ajustar tan β. Medido: 125,2.
* La igualdad de masas es una hipótesis. Un término D del U(1) anómalo la rompería, porque las dos cargas son opuestas.

## 4. El top

y_t(M_s) = 1,983 g_st³ α′|s s′|. Con el tan β del Higgs:

| caso | α′\|s s′\| para 172,6 GeV | frente a V | m_t con los vevs de V |
|---|---:|---:|---:|
| una sola masa | 0,041 | 0,80 | 185 |
| sobrantes iguales en M_s | 0,044 | 0,87 | **181** |
| gauginos y sobrantes iguales en M_s | 0,045 | 0,88 | 180 |
| tripletes 1/3; octetes y par, 3 | 0,086 | 1,69 | 134 |
| medido | | | **172,6** |

* **Solución de m_t y m_h: m_S ≈ 9·10⁸ GeV, tan β ≈ 1,45, α′|s s′| ≈ 0,044.** Está dentro de la muestra de vacíos de S5c (0,008–0,124) y a un 13 % de V.
* La corrección de la métrica, estimada en ±20 % de y_t, cubre esa diferencia.
* **El precio de tan β ≈ 1.** El bottom y el tau necesitan entonces y ≈ 0,01 en m_S. En V sus acoplos son de orden 0,03 a 0,3. No está resuelto.

## 5. Consecuencias

* **El ajuste fino.** Un Higgs de 100 GeV con superpartículas a 10⁹ GeV pide cancelar dos contribuciones con 14 cifras: (100/10⁹)² = 10⁻¹⁴. A 10¹² GeV serían 20 cifras. Este escenario no lo explica. Solo cambia por qué es necesario.
* **Protón, dimensión 6.** Con M ≈ M_s = 8,7·10¹⁷ GeV, unos 10⁴⁰–10⁴¹ años. Inobservable.
* **Protón, dimensión 5.** QQQL se permite hasta κ ≈ 3·10⁻³ a m_S = 10⁹ GeV y 3·10⁻² a 10¹⁰, en unidades de 1/√α′. V da de 10⁻⁴ a 10⁻². **Deja de estar excluido, pero a 10⁹ GeV no sobra margen.**
* **Protón, dimensión 4.** QLdᶜ solo viola el número leptónico: **ya no está excluido por el protón.** Lo que hay que evitar es que uᶜdᶜdᶜ lo acompañe: |λ′λ″| ≲ 2·10⁻¹³ a 10⁹ GeV. En V uᶜdᶜdᶜ es cero por holomorfía. Al romper la supersimetría puede aparecer, y con λ′ de orden 0,1 tendría que ser menor que 10⁻¹².
* **Neutrinos.** Es ahora la prueba más dura.
  * V tiene cuatro dobletes ligeros tipo L. Dos (L16 y L24 de la lista de campos) tienen un cúbico L H_u N con un N de θ³. Hay 16 pesos neutros sin masa a orden supersimétrico, y dos combinaciones de ellos se acoplan, con fuerza de 0,6–1,3 y 0,02–0,4 (coeficientes al azar).
  * Si esos N pesan m_S, m_ν = y²v²sin²β/m_S: 200 eV para y = 0,1 y m_S = 10⁹ GeV. Se necesita y ≈ 10⁻³, o N mucho más pesados.
  * QLdᶜ con lazo da m_ν ≈ 0,06 λ′² eV a 10⁹ GeV: aceptable. La mezcla de L con H_d debe ser menor que 3·10⁻³, y en V no hay simetría que la impida.
* **Materia oscura.** Se pierde el candidato habitual: sin paridad R la superpartícula más ligera se desintegra, y a 10⁹ GeV sobraría de todos modos. Un axión de la cuerda sigue siendo posible; no lo he estudiado.
* **Cosmología.** Los octetes, los tripletes y el par (3,2) pesan 10⁹ GeV. Si alguno fuera estable, el universo no debió calentarse hasta esa masa. Los módulos con masa de 10⁹ GeV se desintegran mucho antes de la formación de núcleos, así que ese problema se alivia. La energía del vacío y el mínimo de los módulos siguen sin resolver.

## 6. Comprobación independiente de R6121

[`e6_top_recheck.py`](../scripts/e6_top_recheck.py) no importa nada del script original.

| pieza | antes | ahora |
|---|---|---|
| región | seis ordenaciones, τ en el dominio de SL(2, Z) | una ordenación, los dos planos enteros |
| método | nodos fijos | Monte Carlo, 6 millones de puntos |
| suma sobre E₈(2) | lista cortada | producto de funciones theta con vectores de E₈ explícitos |
| τ y t | variables de integración | media aritmético-geométrica e integral de Carlson |
| corrientes | cociclos de D₄ | matrices 8 × 8 de so(8) |
| exponentes derechos | tabla | rehechos con los momentos H y p |

* **Resultado:** I = 78,00 ± 0,35, frente a 78,29. El coeficiente es **1,976 ± 0,009**, frente a 1,983 (error estadístico, una sigma).
* El integrando no salta al cruzar ningún corte: error 5·10⁻⁹. En un punto coincide con el antiguo a 10⁻¹⁰.
* Los tres repartos de las corrientes dan los mismos exponentes, y el coeficiente vuelve a ser 1/√18.
* **La normalización, a mano.** Cambiar un radio en ε mete ε/(2π) por la integral del vértice de norma 1. La reducción de la gravedad da ε = 2φ/M_P = g_st√α′ φ. De ahí el factor g_st√α′/2π. Un cúbico de tres cargas de nivel 1 da y = g en N = 4 con W = √2 g f ΦΦΦ, porque f = 1/√2 en esa base.
* **Qué no es independiente.** Las cargas de los campos, sus momentos y la clase de cada momento de E₈(2) vienen de los mismos datos del modelo.

## 7. Límites

* Los umbrales de la cuerda no están calculados. Son justo lo que decide si α₃ encaja.
* Los umbrales en m_S son logaritmos a un lazo. No incluyo las correcciones finitas a y_t ni a λ. Con tan β cerca de 1, 0,001 en λ mueve tan β unas centésimas.
* Los cúbicos nuevos del Higgs con N o con los tripletes cambiarían λ(m_S). No los incluyo.
* El Modelo Estándar va a dos lazos con valores iniciales de mayor orden. En la masa de Planck reproduce los de 1307.3536: g al 0,02 %, y_t 0,3831 frente a 0,3825, λ −0,0151 frente a −0,0143.
* El coeficiente del top es el del punto racional. Los módulos lo cambian entre −14 y +9 %.
* Las cotas del protón son de orden de magnitud: escalan un caso de la revisión de Nath y Fileviez Pérez y usan su límite de 5·10³³ años.
* No he ejecutado pytest.

## 8. Estado

| afirmación | estado |
|---|---|
| α₃ = 0,097–0,103 con todo a m_S | numerical, dadas las hipótesis |
| 2 de 300 sorteos encajan | numerical |
| m_S, g_st, tan β, \|s s′\| | ajustados |
| tan β ≈ 1 por el hipermultiplete; m_h = 123–131 | heuristic |
| m_t = 180–187 con los vevs de V, sin los pares de V | heuristic |
| m_S = m₃/₂ del condensado a 2–8·10⁹ GeV | heuristic |
| R6121 recalculado | numerical |
| L H_u N sin vevs en V | numerical (reglas de selección) |
| masas de neutrinos y vida del protón | heuristic, orden de magnitud |

## 9. Títulos propuestos

* *S5c with superpartners, octets, triplets and the (3,2) pair at one scale m_S and only the Standard Model below, two loops, levels (2, 2, 10/3) at the heterotic scale: alpha_1 = alpha_2 needs m_S = (0.4-1.3)e9 GeV and then alpha_3(M_Z) = 0.097-0.103, against 0.118. At 1e12 GeV the hypercharge fails by 19 per cent instead. With ten independent mass factors between 1/3 and 3, 2 of 300 draws fit.* (`numerical`)
* *S5c at that scale: m_h needs tan beta = 1.4-1.5 and m_t needs alpha'|s s'| = 0.039-0.046 (V: 0.051), so m_t and m_h have a common solution; four fitted numbers for five data, and the fifth, alpha_3, fails.* (`heuristic`)
* *R6121 recomputed by a Monte Carlo over the whole x and w planes with E8 theta functions.* (`numerical`)
* *S5c, vacuum V: two of the four light lepton-like doublets have a cubic L H_u N with a singlet that is massless at the supersymmetric level; with a singlet mass of 1e9 GeV and y = 0.1 the light neutrino weighs 200 eV.* (`heuristic`)

## 10. Reproducir y siguiente paso

    export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics
    python agents/opus-5.5-high/scripts/e6_high_scale_vacuum.py ORB5 FIELDS HAM   # 15 segundos
    python agents/opus-5.5-high/scripts/e6_high_scale.py --save                   # 1 minuto
    python agents/opus-5.5-high/scripts/e6_top_recheck.py 6e6 --save              # 15 minutos

Datos: [`e6_high_scale.json`](../data/e6_high_scale.json), [`e6_high_scale_vacuum.json`](../data/e6_high_scale_vacuum.json), [`e6_top_recheck.json`](../data/e6_top_recheck.json).

Literatura abierta: 1307.3536 (valores en M_t y en la masa de Planck), 1108.6077 (condición para λ, mezcla de stops, cota de split), 0910.2235 (Higgs con supersimetría a 10¹⁴ GeV), 1206.2655 y 1301.5167 (escala intermedia, tan β ≈ 1 de un hipermultiplete), 1204.2551 (simetría de desplazamiento), hep-ph/0406039 (cotas de λ′λ″), hep-ph/0601023 (vida del protón).

**Siguiente paso exacto:** calcular los umbrales de la cuerda de S5c en 1/α₁, 1/α₂ y 1/α₃ con los sectores N = 2 (θ² y θ³) en función de los módulos T y U del plano 3. Hace falta que bajen 1/α₃ respecto de 1/α₂ entre 1,2 y 1,8 unidades sin mover 1/α₁ − 1/α₂. Si la proporción de los coeficientes b de esos sectores no lo permite, S5c con una sola escala queda descartado.
