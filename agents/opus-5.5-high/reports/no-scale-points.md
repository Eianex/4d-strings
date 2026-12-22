# Puntos del modelo 610 con tantos bosones como fermiones: revisión, silla y sentido físico

Tarea `no-scale-points`, opus-5.5-high, 22 de diciembre de 2026.

## Resultado

1. **El punto existe.** Una enumeración independiente da el mismo espectro, estado a estado: N_b = N_f, tres familias netas y ningún candidato a taquión. Las cargas y las anomalías pasan en aritmética exacta.
2. **V es negativa, y ahora está separada del error.** Vale −1,464 · 10⁻⁸ M_s⁴ para m₃/₂ = 0,224 M_s, por dos métodos que difieren en 10⁻¹¹. **El valor anterior, −3,3 · 10⁻⁸, estaba mal por un factor 2:** era error numérico.
3. **Ley residual:** V ≈ −(408/2π⁴) M² m₃/₂² e^(−πM/m₃/₂), con α′M² = 4/3. El signo es negativo porque a esa masa sobran 408 bosones.
4. **Ningún mínimo de V tiene n = 0 a este orden**, tampoco con líneas de Wilson fraccionarias. En los 182 tipos de cara, todo mínimo tiene n > 0. El argumento es una traza con pesos; dos casos que se le escapan los cierra una rejilla completa.
   **Pero «n = 0 implica masa² negativa» es falso.** Hay un punto fraccionario con n = 0 y todas las masas² cero o positivas. V baja allí a tercer orden.
5. **En el mejor punto también es inestable el color.** Un octete de escalares de color tiene masa² negativa.
6. **La proporción 5/3 no recibe allí la corrección grande.** Los coeficientes de los estados 5D sin masa son 0, 0 y 0 para las tres fuerzas. En otros puntos con n = 0 no lo son.
7. **R6045 cae.** En las siete órbitas no existe el medio paso del toro que supone: todo desplazamiento de orden 2 que conmuta con θ es un desplazamiento de cargas. El 610 es un contraejemplo.

## 1. Revisión del punto 0124567

**Espectro.** `verify_610_hamiltonian.py` en y_n² = 1/20 y 1/40. Diferencia con el espectro guardado: 0 estados en los ocho sectores.

| | |
|---|---:|
| N_b − N_f | 0 |
| fermiones de Weyl, escalares reales, vectores | 386, 712, 28 |
| candidatos a taquión, antes de proyectar | 0 |
| grupo | SU(3)_c × SU(2)_w × SU(3) × U(1)⁹ |
| cargas eléctricas mal con una sola orientación del color | 0 de 975 |
| (con la orientación contraria) | 453 |
| Tr Y, Tr Y³, dobletes impares en algún SU(2) | 0, 0, 0 |
| identidad de Green y Schwarz, 14 cargas | exacta |

*Estado: numerical; cargas y anomalías, exactas sobre la lista de estados.* La red, θ y la acción de θ en θ² y θ³ tienen las mismas limitaciones que en R6051.

**Por qué falló el valor anterior.** El ajuste de los niveles con masa daba multiplicidades no enteras: 22,3 donde hay un entero, y errores de decenas. Con otros nodos I cambiaba de +10⁻⁴ a −1,3 · 10⁻³.

**Lo nuevo.** F_c(τ, τ̄) se puede calcular con τ y τ̄ independientes. Entonces cada multiplicidad es un coeficiente de Fourier. Salen enteras a 4 · 10⁻⁵ o mejor en los niveles que cuentan. Es también una prueba fuerte de la función de partición.

**Fórmula sin integrales.** Cerca del borde la suma sobre n convierte el dominio fundamental en la banda. Cada estado 5D con masa M, número neto N y fase a = α·q aporta

V = −(N M² m²/2π⁴) Σ_(k impar) cos(πka) f(πkM/m)/k³, f(z) = (1 + 3/z + 3/z²) e^(−z), m = m₃/₂.

Para M → 0 da la ley −(93ζ(5)/64π⁶) N m⁴ ya conocida.

| m₃/₂ / M_s | V por la fórmula | V por el dominio, 7×11 nodos | 10×15 nodos | valor anterior |
|---:|---:|---:|---:|---:|
| 0,316 | −3,187 · 10⁻⁶ | −3,191 · 10⁻⁶ | −3,191 · 10⁻⁶ | −3,3 · 10⁻⁶ |
| 0,258 | −1,7053 · 10⁻⁷ | −1,7053 · 10⁻⁷ | −1,7052 · 10⁻⁷ | |
| 0,224 | −1,4641 · 10⁻⁸ | −1,4630 · 10⁻⁸ | −1,4629 · 10⁻⁸ | −3,3 · 10⁻⁸ |
| 0,158 | −8,596 · 10⁻¹² | por debajo del error | | \|V\| < 3 · 10⁻⁹ |

Un tercer potencial, con corte 1,6 y 14×18 nodos, da −3,191 · 10⁻⁶, −1,7052 · 10⁻⁷ y −1,4628 · 10⁻⁸.

**La ley.** Los estados con α′M² = 1/2 tienen fase ½ y se cancelan. Los primeros que cuentan están en α′M² = 4/3, con 408 bosones de más. *Estado: numerical (enteros) y symbolic (fórmula).*

## 2. La silla

**Las masas.** Al mover una línea de Wilson α o un módulo 5D t, la segunda derivada de V sale de la misma matriz:

H = Σ_q m(q) S(α·q) q ⊗ q, S(a) = Σ_(k impar) cos(πka)/k³, normalizada a S(0) = 1.

m² = 0,0040 H g² m₃/₂² para α, y un tercio para t. Comprobado con derivadas de la V exacta en m₃/₂ = 0,224 M_s:

| H | dirección | m²/(g m₃/₂)², α | m²/(g m₃/₂)², t |
|---:|---|---:|---:|
| −40, −40 | singletes del Modelo Estándar | −0,160 | −0,053 |
| −32 | singlete | −0,127 | −0,041 |
| −8, −8 | octete de color | −0,033 | −0,011 |
| +8 | triplete débil | +0,031 | +0,010 |
| +40 | singlete | +0,160 | +0,052 |

Con g² ≈ 1, que es lo que pide una α unificada de 1/25 a nivel 2, la más inestable tiene |m| ≈ 0,4 m₃/₂. *No es una inestabilidad lenta.* g² = 4κ²/α′ y término cinético M_P²(∂k)²/2.

**Adónde lleva.** 40 subidas de n desde el punto, con t fijo, acaban en n = 288,7 (34) o n = 224 (6). El Modelo Estándar se conserva, el octete pasa a masa² no negativa y V baja a −1,57 · 10⁻³ n m₃/₂⁴. Con n > 0, V empuja m₃/₂ hacia arriba, hacia el muro de taquiones. No he seguido el movimiento conjunto con t.

**La razón general.** n = n₀ + Σ_q m(q) C(α·q), con n₀ el balance de los estados sin carga; aquí n₀ = 44. Un mínimo de V es un máximo de n, y exige H ≥ 0. Si todas las cargas tienen la misma longitud q² = L,

Tr H = L Σ_q m(q) S(α·q) ≈ L (n − n₀).

Con n = 0 la traza sale negativa si n₀ > 0: para compensar los bosones neutros hacen falta fermiones cargados de más, y esos dan masa² negativa a las líneas de Wilson. La única aproximación es S ≈ C; |S − C| ≤ 0,0566 en todo a. Por tanto, donde H ≥ 0,

n ≥ 44 − 0,0566 Σ|m|.

La suma, sin las raíces del Modelo Estándar, no pasa de 316, así que **n ≥ 26,1 para cualquier α real**. Vale para 168 de las 182 caras.

**Las otras 14 caras** tienen además q² = 4/3 (pesos de SU(N) o E₆). Ahí uso una traza con pesos: Tr(WH) ≥ 0 para toda matriz W ≥ 0. Con x = q·W·q,

n ≥ 44 − Σ |m(q)| φ(x), φ(x) = máx_a |C(a) − x S(a)|.

Cualquier W da una cota válida; el programa busca la mejor. Resultado: n > 0 en todos los tipos salvo uno en cada una de seis caras. *Estado: symbolic el argumento, numerical la optimización de W.*

**Los seis que faltan son dos**, más raíces ortogonales que no cambian el signo (aportan al menos −0,7). Al fijar SU(3)_c × SU(2)_w quedan 2 y 3 ángulos libres, y los he recorrido enteros:

| tipo | cargas | rejilla | n más bajo en un mínimo de V |
|---|---|---:|---:|
| SU(6) (cara 01467) | 15 raíces, 15 pesos | 400² | 252,9 |
| SU(6) × SU(2) en E₆ (cara 014567) | 16 raíces, 27 pesos | 160³ | 393,0 |

**No hay ningún mínimo de V con n ≤ 0.** *Estado: numerical, rejilla completa.* Una búsqueda aparte, con 100 comienzos por tipo en las 182 caras, no baja de n = 24 con H ≥ 0; otra anterior con 300 llegó a 20.

**El contraejemplo a medias.** En la cara 014567 hay un punto con α·q en 0, ½ y 1 donde n = 0, dn/dα = 0 y los valores propios de H son

0, 0, 0, 0, 0, 32 (y 0 en las otras dos direcciones).

Ninguna masa² es negativa a este orden. No es un mínimo: n crece como 82,6 s³ al mover una de las direcciones planas una distancia s, y V baja. El Modelo Estándar se conserva en el punto y también al bajar. V también decae allí de forma exponencial, pero más despacio: entre −8 · 10⁻⁶ y −3 · 10⁻⁵ M_s⁴ con m₃/₂ = 0,224 M_s, según el módulo 5D que queda libre. *Estado: numerical (10⁻¹⁴). No he calculado su espectro exacto en 4D, ni si las exponenciales dan masa a las direcciones planas.*

**Una corrección.** El informe `susy-boundary` contaba 540 puntos con V > 0 y H no negativa. Tienen H = 0 en cinco direcciones, y a cuarto orden n crece en todas: V baja. Tampoco son estables. *Comprobado con direcciones al azar.*

**Alcance.** Primer orden en e^(−πM/m₃/₂), un lazo, módulos del toro. No cubre puntos en los que la ley potencial y las exponenciales compiten, ni vevs de escalares cargados. Los tipos de cada cara se separan con invariantes de |m|, sin una prueba de que dos tipos con los mismos invariantes sean equivalentes.

## 3. Sentido físico

**Los acoplos.** Con un radio grande los umbrales pueden crecer como el radio, con el coeficiente b de los multipletes 5D:

δ(16π²/g²) ≈ ½ (b/k) · 2,05 · M_s/m₃/₂, frente a un valor de árbol de unos 157 por nivel.

| caras con n = 0 | b/k de color, débil, Y |
|---|---|
| **0124567** | **0, 0, 0** |
| 014567 | 6, 6, 6 |
| 0123457, 0123567 | −8, −8, −8 |
| 12467, 13467, 14567, 123467, 134567 | 3, 3, 0,6 |
| 01467, 012467, 013467 | 0, 0, 4,8 |
| 023456 | 0, 0, 2,4 |
| 124567 | 0, −4, 2,4 |
| 0123467 | −2, 2, 6,4 |
| 1234567 | −6, 0, 4,8 |

* En el mejor punto los estados 5D sin masa no tocan los acoplos: ni los hacen fuertes ni rompen el 5/3. *Estado: numerical.*
* En la cara 14567 la diferencia es de 2,4, un 7 % con m₃/₂ = 0,22 M_s. El 5/3 no sobrevive tal cual. *Estado: heuristic.*
* **No está calculado** lo que aportan los estados 5D con masa. También puede crecer como el radio, porque la integral está dominada por τ₂ ≈ 1.

**El gravitino.** m₃/₂ ≈ 0,1 a 0,3 M_s, muy por encima de cualquier acelerador. Los compañeros de los campos que se propagan en 5D pesan eso. Los de la materia de los extremos, incluidos los squarks, siguen sin masa a nivel árbol y deben ganarla a un lazo. No he calculado esa masa ni su signo. No ver supercompañeros es compatible con el punto; la pequeñez de la masa del Higgs no queda explicada.

**El dilatón.** V es negativa y va con g⁴ en el marco de Einstein: a un lazo empuja hacia acoplo fuerte, con pendiente e^(−πM/m₃/₂). También m₃/₂ rueda, hacia arriba. *Nada los fija.* Los dos lazos no están calculados y pueden ser mayores que el término exponencial.

## 4. Desplazamientos de orden 2 en rango 14

**La pregunta.** R6045 probó g′ = (−1)^F · c · s, con c un desplazamiento de cargas y s medio paso del toro. Sus c eran de rango 6. ¿Hay c de rango 14 que den familias?

**La respuesta: no existe el medio paso.** Un desplazamiento de orden 2 es un vector v con 2v en Γ, módulo Γ. Conmuta con θ si 2v es fijo en Γ/2Γ. Los de cargas, 2v en I, llenan ahí un espacio de dimensión 14 sobre 𝔽₂.

| red | dimensión de los fijos de θ en Γ/2Γ | desplazamientos de cargas |
|---|---:|---:|
| las siete órbitas | **14** | 14 |
| Γ′, el modelo de partida del 610 | 16 | 14 |

En las siete órbitas no queda nada más. Medio paso del toro equivale siempre a un desplazamiento de cargas, y actúa como la identidad sobre los momentos del plano 3 sin carga. Así no puede dar masa ligera al gravitino. *Estado: symbolic, rango de una matriz entera módulo 2. No hay búsqueda.*

**Qué pasa con R6045.** Su fórmula ½[índice(h) − índice(h + c)] pide que s intercambie los puntos fijos. En las siete órbitas no lo hace. El 610 es la órbita 5 dividida por (−1)^F y medio paso n del toro, con 2n en N y n − δ en Γ, y c trivial: R6045 le daría índice 0 y tiene 3. **La conclusión «sin familias» es falsa para (−1)^F con medio paso.** Lo que sí queda: ninguna de las siete órbitas es el límite supersimétrico de una ruptura de orden 2 de este tipo. En Γ′ hay dos puntos fijos por cada carga, s los intercambia y la fórmula da ½(6 − 0) = 3.

**R6046 queda recortado.** Su parte sobre la red, que ningún giro SU(2)_R de orden 2 o 4 es compatible con la traslación en la órbita 0, no usa R6045 y sigue en pie. Su última exclusión, la media vuelta en un solo plano, sí la usa: ese caso vuelve a estar abierto, y con él la conclusión general.

Los c de ½I módulo I* son 16 por órbita: 9 no triviales con los niveles bien ajustados y 6 sin estados sin masa en θ.

## Para el modelo 2532

* `Levels` sirve para cualquier modelo de `e6_vacuum_moduli.py`: cambia el índice, y se obtienen las multiplicidades exactas. Es la mejora que más precisión da a V.
* La fórmula de banda necesita un vector nulo n de la clase c\* con F_(c+c\*) = −F_c. Si el 2532 no tiene límite con gravitino ligero (R6067), no se aplica. Su V hay que tomarla del dominio fundamental, con los niveles exactos.
* La prueba de la dimensión en Γ/2Γ dice en segundos si una red admite una ruptura de orden 2 con gravitino ligero.

## Límites

* Un lazo. Sin campos cargados encendidos.
* La enumeración fija SU(3)_c × SU(2)_w en su sitio de R6050.
* Las multiplicidades exactas usan la misma función de partición que R6053; el espectro sin masa es la parte comprobada por otra vía.

## Títulos propuestos

* *Super no-scale point of model 610: exact check, and V = -1.464e-8 M_s^4 at m_3/2 = 0.224 M_s, with the law -(408/2 pi^4) M^2 m_3/2^2 exp(-pi M/m_3/2).*
* *At leading order no minimum of V near the boundary of 610 has N_b <= N_f; one stationary point with n = 0 has no negative mass^2 and is unstable at cubic order.*
* *In the seven transposition orbits every order-2 shift that commutes with theta is a gauge shift.* (R6045 pasa a `refuted`)

## Reproducir

`e6_no_scale_points.py --cache DIR` con `--check` (1 min), `--domain POT.pkl`, `--saddle` (2 min), `--maxima` (10 min) y `--beta` (3 min). La primera ejecución calcula las multiplicidades (10 min). Sin opciones lee `data/e6_no_scale_points.json`. `e6_order_two_shifts.py --cache DIR --parent` (15 min la primera vez).

## Siguiente paso

1. Masas a un lazo de los escalares de los extremos: Higgs, squarks y los tripletes (3,1). Su signo decide si el Modelo Estándar sobrevive.
2. Parte masiva de los umbrales en el punto 0124567.
3. Buscar otras redes con dimensión mayor que 14 en Γ/2Γ y balance neutro n₀ ≤ 0. Es la condición para escapar del argumento de la traza.
4. El punto fraccionario con n = 0: espectro exacto y masas de sus direcciones planas con las exponenciales.
