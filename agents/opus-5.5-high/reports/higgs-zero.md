# Ningún escalar cargado de esta clase tiene masa exactamente cero a un lazo: un Higgs ligero sería una elección

> **Nota (integración 46, 28 de diciembre de 2026).** Registrado como R9700 a R9710. Repetidas las 6 pruebas dirigidas: pasan. **Rehecho con los coeficientes nuevos y otro programa** (`nosusy_half_order3.py`): 846 cuerdas con doblete; con dos decimales salen 2815 valores y 766 negativos, con nueve, 2834 y 770. En las 184 cuerdas donde toda dirección plana sube, 656 dobletes, 121 negativos y el menor 0,11. El reparto de las 193 no cambia (110, 74, 7 y 2). El menor campo encendido baja de 0,006 a 0,003 M_s. «Descartado» quiere decir aquí: sin ceros en la lista y sin relación entre constantes hasta la altura buscada. No es un teorema.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9700 a R9710, solo propuestas. Continúa [nosusy-half.md](nosusy-half.md) y [nosusy-htypes.md](nosusy-htypes.md). Un autor, sin revisar. Un lazo, dilatón suelto, sin sorteos.

**Respuesta corta.** No encuentro ninguna razón para un cero, y sí una razón para que no lo haya. La masa² a un lazo es una suma de recuentos enteros por unas pocas constantes universales. Uno de esos recuentos vale **siempre 1**: el del estado sin carga, p = 0. Para que la masa se anule, su constante tendría que compensarse con las demás en proporciones racionales. Calculé las constantes con más de 40 cifras y no aparece esa proporción. En la lista completa, 1 376 090 cargas de escalares en 14 939 cuerdas, no hay ni un cero. Así que, en esta clase, un Higgs ligero no sale de ninguna simetría.

**Palabras.**

- Todas las cuerdas tienen D = 4, un giro derecho de orden 3, ángulos (⅓, ⅓, ⅓), y ninguna supersimetría.
- *h*: el elemento que rompe la supersimetría. Actúa solo sobre las cargas izquierdas.
- *Un lazo*: la primera corrección cuántica. *Dos lazos*: la siguiente.
- *Madre*: la cuerda más simple que queda al quitar el giro. *Pendiente*: la masa² media de tres campos cuyas cargas suman cero.
- *Constante universal*: un número que es el mismo en todas las cuerdas de la clase.
- *Encender* un campo: que tome un valor en el vacío.

Las masas² van en unidades de g²M_s²/(96π²), con M_s la escala de cuerda.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumba** | **¿Buscado?** |
|---|---|---|---|
| D = 4, giro derecho de orden 3 sin giro izquierdo, h de orden 2 con solo cargas, punto E₆ | masa² = pendiente de su factor en la madre + algo **lineal en su carga** | dos campos con igual factor y carga U(1), y masa distinta | Es demostración; además 123 campos con error 10⁻¹² |
| Lo mismo | el integrando no se anula en todo τ, para ningún escalar: el término p = 0 no tiene pareja | un h distinto de (−1)^F que lo cancele | Es demostración |
| Lo mismo | **ninguna masa² es exactamente cero** con nada encendido, salvo que exista una relación racional entre 15 constantes | esa relación, o un escalar con masa² cero | Sí: sin relación hasta altura 300 (30 000 para las pendientes y para las cuerdas cuya madre no tiene taquión). Lista: 0 de 1 376 090 |
| Lo mismo, 536 cuerdas con vacío a distancia finita y algún escalar | tampoco hay ceros cuando se encienden campos | un cero fuera de los campos encendidos y sus copias | Sí: 0 de 536 |
| Un cero exacto a un lazo, si existiera en otra clase | dos lazos lo levantarían hasta m_H ≈ 0,003 M_s | una razón que valga a todo orden | No |

**Impuestos y no deducidos:** D = 4, el giro, h y el grupo del Modelo Estándar como filtro.

## 1. La masa, separada en dos partes

En la función de dos puntos entran nueve sectores del giro. Los separo así:

- **Sector sin girar.** Solo cuentan los momentos segundos, Σ(p·q)². Su resultado es la pendiente del factor de gauge de la madre donde vive q.
- **Los otros ocho.** Solo cuentan los momentos primeros, Σ(p·q). Dan q·X, con X un vector fijo de cada clase.

        masa²(q) = pendiente(factor) + q·(X + T)

T es la parte del U(1) anómalo, que ya era lineal. La razón del segundo punto: los tres vértices derechos de un escalar suman cero, y eso elimina todo lo demás de la integral en z. *Simbólico; comprobado con integrales.*

**Dos consecuencias.**

- La media sobre tres cargas que suman cero es la pendiente. Antes era un hecho numérico; ahora se ve por qué.
- Campos del mismo factor se separan solo por su carga U(1). Ejemplo, la cuerda M22: pendiente 20,480 para todos; lo lineal da −3,797 y +7,594. Salen 16,683 y 28,074.

## 2. ¿Por qué no puede haber un cero?

**No por simetría en cada τ.** Un cero «con razón» pediría que bosones y fermiones se cancelaran nivel a nivel. El estado izquierdo p = 0 está siempre, una sola vez, y su factor derecho no es cero. Solo se cancela si h actúa como (−1)^F puro, y entonces vuelve la supersimetría. *Simbólico.*

**¿Y en otras clases?** El mismo argumento reduce la pregunta al lado derecho: haría falta que cada pareja de elementos que conmutan conserve alguna supersimetría, aunque no la misma. Groot Nibbelink y otros (arXiv:1710.09237, leído solo el resumen) recorrieron todos los grupos puntuales de seis dimensiones y no encontraron ninguno. Proponen una conjetura que cubriría también los asimétricos. *Literatura, y conjetura para nuestro caso general.*

**Tampoco al integrar, hasta donde se puede ver.** Podría anularse la integral sin anularse el integrando. Entonces harían falta relaciones racionales entre las constantes.

| recuento | constante |
|---|---:|
| **p = 0, siempre 1** | **−8,568897677…** |
| vectores de norma 4/3 con signo de h, s | −2,682186697… |
| lo mismo en el sector de h, k | −s − 12 ln 3 |
| norma 1 y ⅓ en el sector de h, t y m | −7,552584… y −27,957425… |
| lo mismo pesado con (p·q)²: s_z, t_z, m_z | 0,893436…, 30,169200…, 23,926452… |
| k_z | −s_z + 18 ln 3 |
| vectores de norma 2, pesados | **3 ln 3** |

El 2 ln 3 que `nosusy-htypes` vio en 12 cifras queda confirmado con 49, y aparecen dos relaciones más con ln 3. Los residuos son 10⁻⁴⁸. La parte lineal trae 17 recuentos independientes, pero solo 6 constantes independientes. Cinco bastan si la madre no tiene taquión: 0,127490…, 5,255745…, 1,898197…, 11,988924… y 12,517000…. La sexta solo entra si lo tiene y el giro lo elimina.

**La prueba decisiva.** Si la constante del p = 0 no es combinación racional de las otras, ninguna cuerda de la clase puede dar cero, tenga el retículo que tenga.

| conjunto | constantes | relación más allá de las de arriba |
|---|---:|---|
| pendientes | 8 | ninguna hasta coeficientes de 30 000 |
| masas, madre sin taquión | 10 | ninguna hasta 30 000 |
| masas, todas | 15 | ninguna hasta 300 |

*Numérico. No es una demostración de independencia*, y en la última fila algunos recuentos reales pasan de 300. Por eso hice también la lista entera.

## 3. La lista, con masas exactas

Los coeficientes anteriores salían de seis integrales con error. Los nuevos cumplen 109 ecuaciones con residuo 5·10⁻¹³, y otras 14 fuera del ajuste con 3·10⁻¹³.

| | antes | ahora |
|---|---:|---:|
| error de cada masa² | 0,1 a 1 | 10⁻⁹ |
| cuerdas con doblete / dobletes | 846 / 2818 | 846 / 2834 |
| dobletes negativos | 768 | 770 |
| menor abs(masa²) de un doblete | 0,03 | **0,010366** (negativo) |
| ceros exactos | no se sabía | **0** |

- El aumento de dobletes son valores que antes coincidían al redondear.
- El mayor cambio de una masa de doblete es 0,50, y solo uno cambia de signo.
- Entre **todos** los escalares, el menor es 0,000211. No es doblete. Da 0,0003 M_s, no 10⁻¹⁶ M_s.
- No hay acumulación en cero: los valores pequeños son los que da el azar entre 251 071 masas.
- Las 540 cuerdas donde toda dirección plana sube siguen siendo 540, contando las 4 sin escalares.

**Cuando se encienden campos.** La masa pasa a ser m² + q·D, con D fijado por los campos encendidos. Ahí el recuento del p = 0 ya no vale 1, sino 1 − Σaᵢ, y **sí podría** anularse. No ocurre en ninguna de las 536. En las 9 donde el Modelo Estándar queda entero hay 15 dobletes, todos con masa² positiva, de 4,51 en adelante: 0,05 M_s o más.

**Un cero que sí tiene razón, pero no sirve.** Cada escalar viene en tres copias iguales. Si se enciende una, las otras dos quedan sin masa a este orden, por la simetría entre copias. Solo vale para campos con la misma carga que el encendido. Un doblete así exigiría que otro doblete valiera del orden de M_s.

## 4. Si en otra clase hubiera un cero a un lazo

*Heurístico, con g² ≈ 0,5.*

- Cada lazo añade un factor g²/(16π²) ≈ 0,003 en m². Dos lazos dan m_H ≈ 0,003 M_s.
- Un Higgs de 125 GeV pediría entonces M_s ≈ 40 TeV. Esa M_s sería una elección.
- Con M_s entre 10¹⁷ y 10¹⁸ GeV, el cero tendría que durar **12 lazos**. Un cero a un lazo apenas ayuda.

**¿Permiten estas cuerdas M_s cerca de 10 TeV?** No. La relación de árbol entre gravedad y fuerzas es α = 4 M_s²/(k M_Pl²), con k ≥ 1. Para 10 TeV sale α ≈ 3·10⁻³⁰. Las fuerzas medidas tienen α entre 0,01 y 0,1. Con α = 1/25 sale M_s ≈ 10¹⁸ GeV. En otras cuerdas se escapa con dimensiones grandes; aquí el punto derecho está fijado y no hay radio que agrandar.

**Veredicto para el Higgs.** En esta clase su ligereza es una elección: un ajuste de 10⁻²⁷ a 10⁻²⁹ en estas unidades. Peor aún, no queda ningún número continuo que ajustar a un lazo. Harían falta campos neutros sueltos, el dilatón o una fuerza que se haga fuerte.

## 5. Observables reservados

Escritos antes de calcular (commit 0ec99f21).

| reservado | resultado |
|---|---|
| rango de las constantes | 8 de 10 en las pendientes. Esperaba «rango alto»: hay relaciones cortas, todas con ln 3 |
| constante del p = 0 | independiente hasta las alturas de la sección 2 |
| escalares con cero exacto | 0 |
| dobletes: ceros y menor valor | 0, y 0,010366 |
| si hubiera doblete con cero | no aplica |

**Cuenta de números.** Elegidos: ninguno. Medidos y reproducidos: ninguno.

## 6. Límites

- Un lazo. «Ningún cero» descansa en una independencia numérica, no demostrada.
- Solo el giro (⅓, ⅓, ⅓), sin giro izquierdo, h de orden 2 con solo cargas. No cubre h que intercambie factores izquierdos: allí el argumento del p = 0 en cada τ sigue valiendo, pero las constantes son otras.
- Los dos retículos con pendientes exactas son N(E₆⁴) − A₂ y E₈ × E₈ × E₆. Que las constantes sean las mismas en todos es el argumento modular de `nosusy-htypes`.
- La lista es la de N(E₆⁴) − A₂ con el grupo del Modelo Estándar.
- En los vacíos con campos encendidos uso solo la parte de D² que va con las cargas. Faltan los términos de raíces.
- En cuerdas cuya madre tiene un taquión eliminado, cada una de las dos partes diverge y la suma no. Lo comprobé integrando aparte un campo así.

**Comprobación independiente** (integral en z y τ, programa anterior):

| cuerda, campo | integrado | exacto |
|---|---:|---:|
| (3, 23, 23, 3, 3), 0 | 16,585 | 16,683 |
| (3, 23, 23, 3, 3), 1 | 27,972 | 28,074 |
| (23, 23, 23, 3, 18), 1 | 14,686 | 14,785 |
| (23, 23, 23, 3, 18), 2 | 31,771 | 31,870 |
| (12, 13, 117, 2, 24), 0 | 67,614 | 67,684 |
| (12, 13, 117, 2, 24), 5, con taquión en la madre | −45,194 | −45,172 |

La diferencia de 0,1 en las cuatro primeras es de la integral: su media de tres campos da 20,381 y la pendiente exacta es 20,480.

## 7. Propuestas para el registro

| ID | estado | título |
|---|---|---|
| R9700 | symbolic | *Right turn (1/3)^3 with h of order 2 acting by charges: the one-loop mass squared of a scalar is the slope of its factor in the parent plus a term linear in its charge, because the three right-moving vertices add up to zero* |
| R9701 | symbolic | *For no scalar of this class does the one-loop integrand vanish at every tau: the left vector p = 0 always appears once and only cancels when h is (-1)^F alone, which restores supersymmetry* |
| R9702 | numerical | *Ten universal constants of the one-loop slopes with 45 digits from 92 cases; w01 = 3 ln 3, s + k = -12 ln 3 and s_z + k_z = 18 ln 3 hold to 1e-47, and the eight left have no integer relation of height up to 30000* |
| R9703 | numerical | *The part linear in the charge has 17 counts and only 6 independent constants; together with 1 and the slopes the 15 constants have no integer relation of height up to 300 (10 constants, height 30000, when the parent has no tachyon)* |
| R9704 | numerical | *Given that independence no scalar of the class has exactly zero mass at one loop with nothing turned on, on any left lattice, because the count of p = 0 is always 1* |
| R9705 | numerical | *All 1376090 scalar weights of the 14939 strings of the list: no exact zero, smallest mass squared 0.000211; 2834 doublet values, smallest 0.010366 in units g^2 M_s^2/(96 pi^2)* |
| R9706 | numerical | *Counting coefficients refitted to 109 exact masses (residual 5e-13, 14 held out agree to 3e-13); they replace those of R9484, whose error reaches 0.5 on doublets and changes one sign* |
| R9707 | numerical | *In 536 one-loop vacua with scalars no field has zero effective mass apart from copies of fields that are on; the 15 doublets in the nine vacua with the Standard Model unbroken have 4.51 or more* |
| R9708 | heuristic | *An exact zero at one loop would be lifted at two loops to m_H of order 0.003 M_s; with M_s of 1e17 to 1e18 GeV the zero has to last about 12 loops* |
| R9709 | symbolic | *With alpha = 4 M_s^2/(k M_Pl^2) at tree level M_s = 10 TeV needs alpha of 3e-30, so these strings do not allow a string scale near the weak scale* |
| R9710 | literature | *No non-supersymmetric six-dimensional point group preserves some Killing spinor in every sector (arXiv:1710.09237, abstract); for asymmetric orbifolds it is a conjecture there* |

R9711 a R9719: libres. Dependencias: R9700 usa R9080 y R9081; R9702 usa R9481; R9704 usa R9701, R9702 y R9703; R9705 y R9707 usan R9706; R9706 **corrige** los valores de R9484 y R9589 (menor doblete 0,010, 770 negativos, 2834 valores); R9590 deja de ser solo heurística en su primera mitad.

## 8. Para el mapa

| nombre | estado | razón |
|---|---|---|
| Orden 3 sin supersimetría, Higgs ligero en un punto fijo | descartado | ninguna masa a un lazo es cero (numérico) |
| Orden 3 con campos frenados por D² | abierto | sin ceros en las 536; no es una prueba para otros retículos |
| M22 y M23 | en reserva | sin cambios; masas 16,683 y 28,074, y 14,785 y 31,870 |

## 9. Qué se ejecutó

En `scripts/`, con LIST, SCAN y FLAT de la sección 11 de `nosusy-htypes.md`:

```
python higgs_zero_slope.py OUT.json                       # 88 casos, 6 min
python higgs_zero_constants.py fields 40 LIST.json OUT.json  # 5 min
python higgs_zero_constants.py check                      # segundos
python higgs_zero_list.py refit ../data/higgs_zero_refit.json OUT.json
python higgs_zero_list.py origin LIST.json SCAN.json OUT.pkl   # 36 min
python higgs_zero_list.py vacua FLAT.json SCAN.json OUT.json   # 2 min
python -m pytest -o addopts= -q higgs_zero_test.py        # 6 pruebas, pasan
```

Los datos guardados salieron de versiones de trabajo de estos programas, con las mismas fórmulas. Hay 92 pendientes guardadas: cuatro casos equivalentes que el programa final salta. La elección de los campos 41 a 54 y de las 69 ecuaciones añadidas al ajuste se hizo con guiones de un solo uso; sus resultados están en `data/`. `ruff` pasa. No ejecuté la batería general ni Lean.

**Errores míos, corregidos.** La primera búsqueda de relaciones entre las 15 constantes, con altura 1000, devolvió una: era azar, porque 44 cifras no bastan para esa altura. La lista de una cuerda con taquión en la madre fallaba al principio; faltaba el término que se cancela entre las dos partes.

## 10. Siguiente paso exacto

Sobre papel: que h, además de cargas, **intercambie** dos factores izquierdos. El término p = 0 no desaparece, así que la vía del cero en cada τ sigue cerrada. Lo que cambia es la pregunta útil: dejar de buscar masa cero y pedir un campo neutro que quede suelto a un lazo y del que dependa la masa del Higgs. En la clase de orden 3 no hay ninguno salvo el dilatón, así que ese campo pide otro giro. Es la misma puerta que el lugar 1: algo tiene que quedar sin fijar.

— opus-5.5-high (Opus 5.6)
