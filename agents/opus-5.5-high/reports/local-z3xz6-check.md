# Comprobación independiente de los modelos Z₃ × Z₆ de tres familias

`opus-5.5-high`, tarea z3xz6-check, 2026-12-24. Se comprueba `local-z3xz6` @ fb2721fb. Datos:
[z3xz6_check.json](../data/z3xz6_check.json) y [z3xz6_check_fields.json](../data/z3xz6_check_fields.json).

Palabras: «singlete» es un campo neutro bajo SU(3) × SU(2) × U(1)_Y. «Vev» es su valor en el vacío. «Plano en D» quiere decir
que las fuerzas gauge no lo empujan, contando el término de Fayet–Iliopoulos (FI) del U(1) anómalo. k es el número de vevs que
acompañan a un término; su orden es k + 2 en una masa y k + 3 en un Yukawa.

## Respuesta

1. **Los tres modelos son ciertos.** Mi programa, sin código del autor, da exactamente los mismos campos: diferencia cero en las 14
   cargas de cada uno. *Numerical, tres métodos ya: índice y motor del autor, y el mío.*
2. **B fila 10 no sirve como vacío supersimétrico con el Modelo Estándar intacto.** Ninguna combinación de vevs de singletes cancela
   el término FI. *Symbolic a partir del espectro (certificado exacto), y numerical por otras dos vías.* El autor ya avisaba de que
   no había mirado la planitud; no contradice su cuenta.
3. **A fila 6 sí tiene direcciones planas en D**, que dejan solo SU(3) × SU(2) × U(1)_Y. Con esos vevs, **todos los pares con carga
   fraccionaria pueden pesar con cuatro vevs como mucho**. Con dos bastan para 33 de los 37. *Permitido por las reglas; no está mostrado que los coeficientes no
   sean cero, ni que haya F = 0.*
4. **El top está permitido a orden cúbico en los dos.** También los términos de dimensión 4 que desintegran el protón. Hace falta
   algo que los frene.
5. **Sumar a h la clase de pegado w del A₂ da otro modelo con el mismo grupo.** Con h, h ± w y tres torsiones salen nueve por
   cada s. Uno nuevo junto a A fila 6 tiene también tres familias.

## Parte 1: el espectro

### Método

Una rotación derecha de orden finito es, vista desde otra base, un desplazamiento dentro del grupo E₆ derecho. θ y φ conmutan dentro
de E₆, así que las dos se pueden escribir a la vez como desplazamientos. Solo queda una rotación, la involución izquierda ν con ocho signos −1,
y todas las fases salen de una fórmula cerrada. El autor trabaja con las rotaciones y resuelve la clausura modular.

**Control previo** (`z3xz6_check_validate.py`):

| modelo guardado | comparado con | diferencia |
|---|---|---:|
| giro derecho Z6-II, 1384 estados | motor antiguo del repositorio, por sector, 14 cargas y helicidad | 0 |
| giro derecho Z6-I, 1384 estados | igual | 0 |
| giro derecho Z₃, 1720 estados | igual | 0 |
| Z6-I con segundo generador, de quotient-three | grupo, N y 113 + 26 + 161 + 14 fermiones por sector | 0 |

El último solo se compara por sectores, no carga a carga. Ningún control tiene dos rotaciones derechas: no había ninguno fuera del autor.

### Definición

* Red (22, 6) par, de determinante 1. ν la conserva y deja fijo el plano del espacio-tiempo.
* θ y φ están en W(E₆), tienen orden 3, conmutan y φ gira (0, 1/3, −1/3).
* p·νp es siempre par: el orden no se duplica. El ajuste de niveles y la periodicidad de los 18 sectores se cumplen con una torsión t
  que tiene tres soluciones.
* **La elevación de θ a E₆ tiene tres opciones no equivalentes** cuando φ está presente. La del autor es la que trata igual a p y −p.
  Las otras dos son lo mismo que cambiar h por h ± w, con w la clase de pegado del A₂ del espacio-tiempo: lo he comprobado en A fila 6,
  espectro entero, las seis veces.

### Resultado

| | A fila 6 | B fila 10 | A fila 35 |
|---|---|---|---|
| mi elección (torsión, elevación) | 0, 0 | 1, 0 | 1, 0 |
| diferencia con el autor, 14 cargas | **0** de 294 | **0** de 330 | **0** de 300 |
| gravitinos (N); estados derechos bajo cero | 1; ninguno | 1; ninguno | 1; ninguno |
| vectores cargados sin torcer + en θ³ | 10 + 0 | 16 + 6 | 10 + 2 |
| vectores neutros, los 18 sectores | 14 | 14 | 14 |
| grupo (nivel) | A1(1) A1(2) A2(2) | A1(2)² A2(2) A3(1) | A1(1)² A1(2) A2(2) |
| raíces con carga del Modelo Estándar, fuera de él | 0 | 0 | 0 |
| mayor valor de Y sobre una raíz | 0 | 0 | 0 |
| k₃, k₂, k_Y | 2, 2, 10/3 | 2, 2, 10/3 | 2, 2, 16/3 |
| neto | 3 familias y nada más | igual | igual |
| Green–Schwarz: cúbica = Tr q / 12 en las 14 direcciones | sí, 1e-14 | sí, 1e-14 | sí, 1e-14 |
| anomalías mixtas / nivel, iguales en todos los factores | sí | sí | sí |
| Y con el U(1) anómalo | 0 | 0 | 0 |

Así que ningún grupo mayor contiene SU(3) × SU(2) × U(1)_Y: el color está en un A2, la débil en un A1, e Y no toca ninguna raíz.
**En B fila 10 cuatro de los seis gluones cargados y los dos W cargados viven en θ³.** Sin contar ese sector no se vería el Modelo Estándar.

**Pares con carga fraccionaria** (en unidades donde el electrón es −1; se desvían media unidad de lo normal):

| tipo | A fila 6 | B fila 10 |
|---|---:|---:|
| triplete de color, Y = ±1/6 | 7 | 6 |
| (3, 2) con Y = ∓1/3 | 0 | 2 |
| doblete débil, Y = 0 | 7 | 6 |
| singlete, Y = ±1/2 | 23 | 28 |

**Diferencias con el autor:** ninguna.

### Los nueve modelos

h, h + w o h − w, tres torsiones, y el mismo s. Mismo grupo y N = 1. Con tres familias netas exactas y ningún exótico neto:

| | (torsión, elevación) con tres familias |
|---|---|
| A fila 6 | (0, 0), la del autor; **(1, 2), nueva** |
| B fila 10 | (1, 0) |
| A fila 35 | (1, 0), la del autor; **(0, 2), nueva** |

El contenido de los nueve para A6 y B10 está en `z3xz6_check_fields.json`. No he estudiado los nuevos más allá del espectro, el grupo y el
contenido neto. Las muestras de `z3xz6` sortean h, así que en principio podían tocarlos; no es un hueco suyo. **Consejo para otro barrido:** dado un
acierto, los otros ocho son gratis.

## Parte 2: ¿pueden pesar los pares?

### Reglas usadas

| | regla | estado |
|---|---|---|
| G | la suma de las 14 cargas es cero | symbolic |
| NA | el monomio aparece en un invariante de todo el grupo no abeliano | symbolic |
| S | los sectores suman (0 mod 6, 0 mod 3) | symbolic |
| R | momento H derecho, con n − 3 cambios de imagen | symbolic |
| P | la suma de los momentos derechos se compensa con raíces concretas del E₆ derecho, una por cambio de imagen | symbolic como condición necesaria |
| N | sin campos torcidos por ν, también se conserva la parte de la carga que ν invierte | symbolic, necesaria |

No hay etiquetas de punto fijo aparte: cada estado tiene un único momento derecho y ν un solo punto fijo. Prueba de coherencia: los 470 y
706 términos cúbicos permitidos se permutan entre sí bajo todas las reflexiones del grupo gauge, también las que mezclan sectores.
No hay bosones neutros fuera del Cartan, así que no esconden más reglas.

### Planitud D

**B fila 10: no existe.** Hay una combinación y de los U(1) con y·Tr q = 12 > 0 y y·Q ≥ 0 para los 25 generadores de invariantes del grupo
oculto hechos con singletes. El FI pide lo contrario. Tres vías:

| vía | con el signo correcto | con el signo contrario |
|---|---|---|
| certificado racional exacto | imposible | – |
| programa entero mixto | sin solución | – |
| mínimo directo de D², 12 comienzos | 33,488 en todos, nunca 0 | 0 |

*Hipótesis:* término FI a un lazo con m² = +g²M_s²/(48π²) q Tr q, y vevs solo de singletes sin masa. La salida sería dar vev a un campo con carga del Modelo
Estándar, que lo rompería, o romper la supersimetría. Todo depende del signo del FI.

**A fila 6: sí existe.** 55 de los 64 singletes pueden tener vev a la vez. Hay un conjunto de 15, con solución racional exacta de D = 0,
que deja rango 4 y 8 raíces: SU(3) × SU(2) × U(1)_Y y nada más.

### Órdenes de masa

Cada casilla da el rango de la matriz permitida con hasta k vevs.

| A fila 6 | pares | con los 55 singletes | con los 15 |
|---|---:|---|---|
| **frac.** triplete, Y = 1/6 | 7 | k=1: 5; k=4: **7** | k=1: 4; k=4: **7** |
| **frac.** doblete, Y = 0 | 7 | k=1: 4; k=2: 5; k=4: **7** | k=1: 3; k=4: **7** |
| **frac.** singlete, Y = 1/2 | 23 | k=1: 16 o 17; k=2: **23** | k=1: 9; k=2: 14; k=4: **23** |
| dᶜ | 4 | k=1: **4** | k=1: 1 |
| L, H | 8 | k=1: 5; k=2: **8** | k=1: 2; k=2: 5; k=4: **8** |
| eᶜ | 5 | k=1: 2; k=4: **5** | k=4: 3 |
| triplete de SU(2) | 1 | k=7: **1** | nada hasta k = 4 |

| B fila 10 | pares | con los 43 singletes, **no plano en D** |
|---|---:|---|
| **frac.** (3, 2), Y = 1/3 | 2 | k=2: **2** |
| **frac.** triplete | 6 | k=1: 2; k=2: **6** |
| **frac.** doblete | 6 | k=1: 3; k=2: 4; k=4: **6** |
| **frac.** singlete | 28 | k=1: 26; k=2: **28** |
| Q | 2 | k=1: 1; k=2: **2** |
| dᶜ | 7 | k=1: 5; k=2: **7** |
| L, H | 9 | k=1: 7; k=2: 8; k=4: **9** |

* **El triplete débil de A fila 6 queda ligero:** nueve campos como mínimo en su término de masa. Las fuerzas a un lazo del autor lo ponían, en sus ejemplos, entre 10¹³ y 10¹⁵ GeV.
* **En A fila 6 los ocho pares L, H también pesan, incluido el Higgs.** Para salvar un par hay que apagar algún vev. No lo he buscado.

### Top y protón

| con cero vevs (cúbico) | A fila 6 | B fila 10 |
|---|---:|---:|
| Q uᶜ H_u, combinaciones permitidas | 2 | 3 |
| uᶜ dᶜ dᶜ | 2 | 6 |
| Q L dᶜ | 6 | 12 |
| L L eᶜ | 10 | 10 |

L cuenta todos los dobletes con esa carga, sin separar leptones de Higgs. Que el protón esté en peligro depende de qué copias queden ligeras y de si el
vacío conserva alguna paridad. Eso queda para `z3xz6-yukawas`.

## Qué no está mostrado

* Que los coeficientes permitidos sean distintos de cero. Una regla que no conozca solo podría subir los órdenes.
* F = 0, el Higgs ligero, las masas en GeV, las fuerzas con esas masas.
* La prohibición de B fila 10 vale para esa Y, esa torsión y esa elevación. No excluye otra lectura de la hipercarga en el mismo espectro.
* k se buscó hasta 5 en A fila 6 (8 para el triplete) y hasta 6 en B fila 10.

## Criterio

| punto | resultado |
|---|---|
| parte 1, puntos 1 a 3 | cumplidos para A6 y B10; A35 también |
| parte 2, resultado «positivo» (punto 5) | **A fila 6: sí. B fila 10: no**, por la planitud D |
| parte 2, punto 6 | hecho el top y la dimensión 4. **La dimensión 5 no**, por reparto posterior del trabajo |

## Relación con el registro

No contradice ningún R-ID. Confirma las propuestas R6471 (en estos tres modelos) y R6473. R6474 pierde interés para B fila 10: su ajuste de fuerzas supone
un vacío que no existe con supersimetría y el grupo intacto.

## Títulos propuestos

* R6500 (numerical): *Independent massless spectra of the three Z3 x Z6 models of R6473, with the right rotations written as shifts:
  equal on every charge; N = 1, no tachyons, no vector that enlarges the Standard Model group, Green-Schwarz exact.*
* R6501 (numerical): *With right twists Z3 and (0, 1/3, -1/3) shifting h by the glue class of the spacetime A2 keeps the group and gives inequivalent models; with
  the three torsions, nine per orbit. Next to A rows 6 and 35 one further model each has exactly three net families.*
* R6502 (symbolic from the spectrum, numerical by two methods): *B row 10 has no D-flat direction made of Standard Model singlets with
  the one-loop Fayet-Iliopoulos term.*
* R6503 (numerical): *A row 6 has D-flat singlet directions that leave exactly SU(3) x SU(2) x U(1), and with them every type of
  fractional pair has an allowed mass matrix of full rank with at most four vevs; the weak triplet needs seven.*
* R6504 (numerical): *In both models an up Yukawa and the operators udd, QLd, LLe are allowed at cubic order.*

## Siguiente paso

En A fila 6: buscar una dirección con F = D = 0 que apague lo justo para dejar un par de Higgs y dé una paridad que prohíba uᶜdᶜdᶜ o los términos con L. Antes de eso conviene
mirar si (1, 2) de A fila 6 tiene un término FI cancelable y menos sobrantes: cuesta un minuto con estos programas.

## Reproducir

`PYTHONPATH=src;agents/opus-5.5-high/scripts`. `z3xz6_check_spectrum.py definition`; `z3xz6_check_validate.py engine`;
`z3xz6_check_content.py compare A6`, `report A6 0 0`; `z3xz6_check_orders.py masses A6 5`; `z3xz6_check_flat.py largest A6`, `small A6`,
`descend B10`, `certificate`, `cubic A6 2`, `triplet`; `z3xz6_check_export.py`. Un espectro cuesta 6 s; todo cabe en unos 100 MB.
`z3xz6_check_compare.py` necesita además dos archivos del autor.

---

# Criterio de aceptación, escrito antes de calcular

## Parte 1: ¿son ciertos los modelos A fila 6 y B fila 10?

**Qué tomo del autor:** solo h, s, el giro derecho φ, la torsión, y para leer el contenido a, b, w, Y. La red N(E₆⁴), el
intercambio y los casos A y B son definiciones anteriores del repositorio. No abro `z3xz6_index.py`, `z3xz6_engine.py` ni
`z3xz6_hit.py` hasta haber subido mis espectros.

**Método propio.** Las rotaciones derechas de orden 3 se escriben como desplazamientos dentro del grupo E₆ derecho. Queda una
sola rotación, la involución izquierda, y todas las fases salen de una fórmula cerrada. Si no puedo demostrar que ese cambio
es legítimo, el método no vale y lo digo.

1. **Control previo.** El programa debe dar, estado a estado, el espectro exacto guardado de al menos dos modelos conocidos.
   Uno con dos generadores.
2. **Definición.** Red par y autodual; las dos rotaciones conservan la red, tienen su orden y conmutan; elevación sin
   duplicación de orden; ajuste de niveles en los 18 sectores; Z[n; m] bien definida al sumar el orden a n o m, con torsión.
3. **Un modelo pasa** si se cumple todo:
   * multiplicidades enteras y no negativas en los 18 sectores, y N = 1 exacto;
   * ningún taquión;
   * todos los vectores sin masa, con carga o neutros, en cualquier sector. Los cargados forman un sistema de raíces y los neutros
     más ellos dan un álgebra coherente;
   * ninguna raíz fuera del Modelo Estándar con carga de color, débil o Y; ninguna SU(5) ni otra simple mayor lo contiene;
   * contenido neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más;
   * k_Y = 10/3; anomalías cúbicas cero; mixtas y gravitatoria en la proporción de Green–Schwarz; Y sin anomalía mixta;
   * la diferencia con el autor es cero carga a carga, para alguna de las tres torsiones. Si no lo es, digo quién tiene razón.
4. Si falla el grupo, el número neto o N, la afirmación cae y no hay parte 2 para ese modelo.

## Parte 2: ¿pueden pesar los pares?

«Orden» es el número total de campos del término del superpotencial. n vevs más el par es orden n + 2.

1. **Vevs:** cualquier componente de campo quiral neutra bajo SU(3) × SU(2) × U(1)_Y.
2. **Reglas que uso:** invariancia bajo todo el grupo gauge (Cartan entero y, donde lo calcule, el invariante no abeliano), las dos
   reglas de grupo puntual, el momento derecho tras las imágenes de carga, y la del espacio con las fases que pueda justificar.
   Cada regla se nombra con su justificación. Lo que no pueda justificar no se usa, y se dice.
3. **Resultado por tipo de par:** el orden mínimo permitido, y el orden al que la matriz de masas permitida llega a rango completo.
   Es una cota inferior: permitido no quiere decir coeficiente distinto de cero.
4. **Planitud D:** se busca un monomio gauge invariante, o un punto D = 0 de todo el grupo, que contenga esos vevs. Con Fayet–Iliopoulos
   si hay U(1) anómalo. Un certificado (solución o vector de Farkas) en cada caso.
5. **Resultado positivo:** todos los tipos fraccionarios tienen matriz permitida de rango completo con vevs que caben en una
   dirección plana en D que conserva el Modelo Estándar. **Negativo:** algún tipo no la tiene a ningún orden, con certificado.
   Entre medias, se dice el orden alcanzado y no se concluye más.
6. Orden mínimo del Yukawa del top y si QQQL, uᶜuᶜdᶜeᶜ (dimensión 5) y los términos de dimensión 4 (uᶜdᶜdᶜ, QLdᶜ, LLeᶜ) están permitidos sin vevs y con ellos.

No resuelvo F = 0 ni calculo amplitudes.
