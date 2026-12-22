# Umbral absoluto y control de acoplamiento a V≈64

22-XII-2026 · Complemento al término universal que faltaba en
High R6039/R6040/R6041 (1fb833c, integrado 5fa2403),
y a nuestra [identidad diferencial exacta](OPUS-E6-ORBIT0-PLANE3-THRESHOLD-EXACT.md).

**Resultado:** el término universal no es despreciable. En la
normalización de acoplos de High, el umbral absoluto de color
(igual al débil en la geometría orbital) en V64 es ≈74,99
por unidad de nivel, que corresponde a +11,93 unidades de
α₂^(-1). Aún no es una demostración de perturbatividad del
vacío con campos encendidos. Separamos el coeficiente
asintótico exacto del cálculo finito numérico y del
diagnóstico fenomenológico.

## 1. Completación modular y pendiente absoluta exacta

En las convenciones del umbral de High, para un vector unitario
v del Cartan la inserción por unidad de nivel es (v·p)²/2.
Su completación modular es

    (v·p)²/2 − 1/(8π τ₂).

El término de contacto se deduce directamente diferenciando la
transformación S de la theta jacobiana con variable química
z: el término cuadrático se transforma con añadido
−iτ Θ/(4π); la transformación de 1/τ₂ cancela dicho término
con coeficiente 1/(8π). Se ha comprobado numéricamente la
covariancia del índice completado de cada subórbita ante S
a ≲10⁻¹² en varios τ. En una diferencia de dos operadores
unitarios el contacto cancela, como en la prueba anterior.

En el límite 6D, el índice sin inserción F0(q) (en la
normalización de la suborbifold Z3 del bulk, antes del 1/2
de Z6) es de peso −2. Su único polo es −2 q^(-1) del
vacío no torcido. El término constante, directamente del
espectro que reconstruimos, es

    480 = −2·24 − 2·60 + 2·81 + 2·243.

La modularidad fija F0=−2 E4 E6/η^24: no existe forma
holomorfa de peso −2 sin polos. Una inserción Q normalizada
de peso cero con constante β (la traza de beta 6D
reducida N=2) tiene completación

    Fhat_Q = FQ − F0/(8π τ₂)
           = β − (1/12)[Ehat2 E4 E6/η^24 − j + 1008].

En efecto FQ−E2 F0/24 es modular holomorfa de peso cero
salvo el polo q^(-1)/12, y la constante de FQ es β.
La expresión de corchetes es la parte universal habitual
de teorías N=2 con un tensor, cuya integral es 4π
([arXiv:1812.06915](https://arxiv.org/abs/1812.06915),
ecs. 3 y 8, en las mismas convenciones de la
completación). Por la densidad de la torre y el factor
1/2 de la subórbita, el término absoluto líder es

    lim_(V→∞) (Δ_a/k_a)/V = π/(24√3) (β_a/k_a − 12).

Para los seis rayos útiles/no útiles de D4 y también los
seis A2^10, color/débil tienen β/k=30. Por tanto
Δ_C/k_C tiene coeficiente positivo 18π/(24√3)=1,36035,
y α₂^(-1) tiene coeficiente 3/(8√3)=0,21651.
El término universal reduce el coeficiente que se
obtendría de la inserción diferencial sola. No lo anula.
Para Y de la rama negativa β/k=78/5, el coeficiente
absoluto es también positivo (β/k−12=18/5).
Este resultado líder no necesita una aproximación
numérica de la cola de la integral.

## 2. Cálculo absoluto de la subórbita g² a V finito

Reutilizamos la separación exacta I→B⊕L.
B se separa a su vez en diez planos positivos ortogonales,
ocho A2 y dos A2(2), de índice81 en B. La red de estos
diez planos junto con L tiene 3888 clases en I y 34992
en I*. En cada plano enumeramos los momentos pertinentes
por LDL exacto. Los coeficientes del polinomio theta de
B se obtienen por convolución entera (denominador de
exponentes18). En el no torcido las fases de orden3 se
acumulan como tres clases enteras, con peso final −2 o+1;
los torcidos son enteros y se proyecta el nivel. La
inserción de color en esta base es también entera tras
escalar, y se verifica su denominador. Se multiplican
por la serie de η^(-24) entera. Se incluyen tanto la
traza escalar como la inserción cuadrática.

**Integración:** en F con τ₂≥1, la integración exacta
en τ₁ selecciona nivel igual. Para exponentes
E = p_R²/2 + h_R (en la convención del integrando,
e^(-2π E τ₂)), se integran los términos de carga por
E₁(2πE) y los términos de contacto por E₂(2πE)/(8π),
donde E_n es la integral exponencial; la beta sin masa
se resta antes. Todo el infinito de la tira se trata así
sin ajustar una exponencial en τ₂=3,5. En la banda
curva √3/2≤τ₂≤1, cada Fourier entero se integra
analíticamente en τ₁, incluidos los términos polares
no físicos, y se usa Gauss en la variable
a=√(1−τ₂²). La comprobación de 20 y 40 nodos en esa
banda da diferencia ≲10⁻¹³.

| V | Δ_C/k_C de subórbita g² |
|---:|---:|
| 1 | 0,71020 |
| 4 | 2,97402 |
| 16 | 17,04297 |
| 32 | 37,73855 |
| 64 | 80,21487 |

Cortamos p_B²/2≤6 o7, y la mayorante positiva de L a16
o20, con acuerdo a unos 5·10⁻⁶ en V64. La convolución
entera en las dos truncaciones reproduce el cálculo
separado con fases complejas redondeadas. Se comprueba
la igualdad de los resultados de color en un rayo
positivo, uno negativo y uno de pendiente diferencial
cero. En V64, las dos piezas de esta integral (que
por separado no son invariantes modulares) son
+129,08553 de inserción y −48,87066 de contacto.
Sólo su suma es nuestra estimación absoluta.
Es **convergencia numérica**, no una cota certificada
analítica de todos los coeficientes omitidos.

Contrastamos el índice completado de g² a V1 con el
motor modular independiente de High: por ejemplo
τ=0,21+1,23i da
23,0115978284−68,2789447945i, coincidencia ≈5·10⁻¹¹.
También el diferencial exacto del artículo previo coincide
con los valores crudos de High en 36 combinaciones de
rayos, V=1,4,64 y τ, error máximo 3,1·10⁻¹⁰.

## 3. Términos fijos y escala en la aproximación de High

Las otras dos subórbitas no ven el boost. Usamos sus
trazas de High completadas modularmente. Para la
sustracción infrarroja reconstruimos también el
índice escalar, incluyendo los osciladores
transversales que no participaban en su traza
cuadrática. Los índices escalares de g y g³ son
76 y48, respectivamente; las betas normalizadas
son2 y4. Integración periódica por separado de la
tira rectangular, banda curva y cola de contacto
analítica. El pequeño resto masivo en la cola se
ajusta numéricamente; con cortes 2,5,3 y3,5:

| Subórbita | Δ_C/k_C independiente de V |
|---|---:|
| gcd1 | −3,3037 aproximadamente |
| gcd3 | −1,9252 aproximadamente |

En total −5,2289. Ésta es una estimación numérica
de la constante, no el control exacto de q ni de las
colas del cálculo previo. Para gcd1, el censo independiente de masas E=0,1/6,1/3, incluyendo la parte transversal, reproduce la cola a corte3,5 a 2,2·10⁻⁵. La incertidumbre observada
al variar corte y cuadrícula es <0,0002; no se usa el
integrando doble precisión a τ₂ muy grande, donde
los términos polares cancelan sólo al integrar τ₁.

Con α₂=α₃ por igualdad de sus umbrales en el modelo
orbital, una revisión de las ecuaciones de High
R6040 que usa **su mismo** contenido R6019 a un
lazo y su relación de árbol M_s=5,27·10¹⁷ g_s GeV
debería descontar el umbral absoluto al extraer
g_s del acoplo a M_s:

    α₂,árbol^(-1) = α₂,run^(-1) − 2 Δ_C/(4π k_C),
    g_s² = 8π / α₂,árbol^(-1).

Con el diferencial exacto, interpolando localmente la
integral absoluta (calculada en V63,5,63,6,64):
V≈63,59; M_s≈4,82·10¹⁷ GeV; m_S≈1,72·10¹⁶ GeV;
α₂,run^(-1)≈41,92, corrección absoluta≈+11,85,
α₂,árbol^(-1)≈30,07, g_s≈0,914.
Es un **diagnóstico a un lazo, condicional** a las
hipótesis de High, no una nueva predicción de unificación
física. No hemos calculado el umbral gravitatorio que
modifica la relación con Planck ni el potencial de dilatón
ni los umbrales universales adicionales de ruptura.

La corrección a α₂ es aproximadamente el 39% de su
valor de árbol. El tamaño de la corrección no es
paramétricamente pequeño; un solo cálculo a un lazo
no demuestra perturbatividad. El g_s citado es el
acoplamiento de gauge de cuerda 4D de High, no una
identificación del acoplamiento de género 10D.

Otra medida independiente de control: los momentos
gravitatorios saturados del plano tienen
M_n²/M_s²=2(m²+n²−mn)/V. El área física de su toro
de momentos dual, en esa normalización, es
A=4π²V/(√3 M_s²). En el bulk el color/weak nivel2
es la diagonal de dos SU3 de nivel1 intercambiados
por la reflexión, y el área física de la reflexión
es A/2; por tanto g_6²≈A g_(4,árbol)² al reducir
el término cinético. El parámetro dimensional de
estimación de lazos 6D al corte M_s es

    g_6² M_s²/(4π)^3 = V/[4√3 α₂,árbol^(-1)] ≈ 0,305.

Multiplicado por el Casimir SU3 (3) da ≈0,916,
y por el índice total de hipers (18, pues
2ΣT−2C_A=30) da ≈5,49. Son indicadores NDA,
no un cálculo de dos lazos; los índices BPS
pueden tener cancelaciones que esta estimación
no recoge. El escenario no está descartado por
positividad del acoplo visible a un lazo, pero
**no hay un régimen claramente débil demostrado**
a ese volumen. Hace falta un mecanismo de
ruptura/moduli y/o un control no renormalizador
más fuerte para poder afirmar que la extrapolación
es física.

Reproducir el cálculo numérico con High 1fb833c:

    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_plane3_threshold_absolute.py --cut 6 --majorant 16
    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_plane3_threshold_absolute.py --cut 7 --majorant 20
    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_threshold_fixed_orbits.py
    PYTHONPATH=/ruta/high/src:/ruta/high/agents/opus-5.5-high/scripts \
      python agents/dot/scripts/opus_e6_orbit0_plane3_matching.py

Los cortes son parámetros de convergencia numérica,
no límites de grado de una afirmación de selección
exacta.
