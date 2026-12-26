# Ruptura de SU(3)⁷ al grupo del Modelo Estándar

> **Corrección (26 de diciembre de 2026, integración 19).** `su3-7-vacuum.md` calcula los términos cúbicos: det E_i y P_iE_iF_i son cero exacto. Los puntos de R7944 y R7945 son ceros de un W de juguete, no vacíos del modelo, y la regla R de R7947 está mal. El punto especial es exacto solo hasta grado 13.

Tarea `su3-7-breaking`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R7940 a R7947 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular (primer commit de la rama) y están al final sin cambios. Un autor, nadie lo ha revisado.

## 0. Resultado

1. **El espectro se confirma sin el motor.** Contando vectores de la red salen los mismos campos que en R7926: 56 vectores, 302 fermiones
   quirales más 56 gauginos = 358, las siete anomalías cero. *Comprobado con código, dos métodos independientes.*
2. **No es un modelo ya guardado.** Su acción izquierda invierte 8 direcciones con det I = 768; ninguna de las 23 acciones de la clase
   A₂³ guardada con esas raíces tiene esos números, y ningún contenido guardado tiene su grupo.
3. **Hay 12 elecciones** de color, fuerza débil e hipercarga con familias completas y nada más quiral, diagonales incluidas: 8 aisladas y
   4 rectas de hipercarga. **Las 12 dan tres familias.** La hipercarga de R7927 no era «una de dos por par»: es un punto de una recta.
4. **Se rompe al grupo exacto del Modelo Estándar.** Con D = 0 (los 48 generadores que actúan) lo hacen siete lecturas; con D = 0 y F = 0 en
   todos los términos cúbicos permitidos he encontrado ceros en **seis**. Queda aparte un SU(3)_Z oculto sin materia cargada salvo un adjunto.
5. **La mejor es una que el informe anterior no podía ver: color = diagonal de Y₁ e Y₃ (conjugado).** Niveles (2, 2, 10/3), k_Y/k₂ = 5/3,
   ningún estado con carga fraccionaria. En el punto genérico quedan **exactamente tres Q y tres uᶜ, sin parejas de más**, y sobran 3 parejas d,
   3 parejas e, 8 parejas de dobletes leptónicos (6 o 12 en algún punto; ahí van incluidos los Higgs), 2 octetes y un triplete débil. Refinado con un segundo código: V = 4·10⁻¹²⁶.
6. **Se lee como trinificación con familia gauge.** Tras encender A, color = Y₁+Ȳ₃, izquierda = X₃, derecha = X₁, y **las tres familias son
   el triplete de X₂**: toda la materia ligera de color es el multiplete D₁ entero (Q y D) y el D₃ entero (uᶜ y dᶜ), un ejemplar de cada uno.
7. **Lo que no sale.** No hay Yukawa del top a orden cúbico en ninguno de los puntos leídos (lo primero permitido es grado 5 en la mejor,
   dos valores de campo). **El protón no está protegido exactamente**: QQQL y uude están permitidos a grado 7. F = 0 está comprobado a orden cúbico;
   a órdenes altos solo hay puntos especiales protegidos hasta grado 7. **Es un candidato abierto, no un vacío resuelto.**

## 1. Comprobación independiente (R7940)

`su3_7_check.py`, no importa el motor ni lee su espectro. Se listan vectores de norma fija y se proyecta con las fases de g:

| sector | condición | estados | campos |
|---|---|---|---|
| sin girar | raíces, e(p·h) y signo del intercambio | 56 vectores; 27 por cada uno de los planos 1 y 2; 54 en el 3 | B₁, B₂; B₃ y A |
| g | norma 1 en I* + h | 27 | F₁, F₂, F₃ |
| g² | norma 2 en I₂* + 2h: 216 en parejas, 27 fijos | 108 | D₁, D₂, D₃, E₁, E₂, E₃ |
| g³ | norma 1 (78) y 8 osciladores | 59 | cuatro adjuntos y C |

Con Y₁ y X₁ conjugados (es solo un nombre): A = (3,3,3)_Y; B₁, B₂, B₃ = (3,3,3)_X; C = (3̄,3̄,3̄)_X; D_i = 3̄ de Y_i por (3̄,3̄) de los otros dos X;
E_i = (3̄)_{Yi}(3)_{Xi}; F_i = (3)_{Yi}(3̄)_{Xi}; P_i y P_Z adjuntos de X_i y Z.
**Lo que no se derivó:** el signo que decide si sobreviven los 27 estados fijos de g² y la orientación de C. Se probaron las seis combinaciones;
**solo una cancela las anomalías**, y es la del motor. Los niveles (1,1,1; 2,2,2,2) son los de la norma de las raíces. La hipercarga (2, 2, 10/3)
y las tres familias de R7927 salen de nuevo en la sección 3 con otro programa.

## 2. ¿Es nuevo? (R7941)

* La clase guardada (Z6-I × Z3, 400 contenidos) usa rotaciones derechas plano a plano. Aquí g cambia de sitio dos planos derechos. De los 23 casos
  guardados, los de raíces E₆³A₂² invierten 2, 4, 7 o 10 direcciones, con det I = 12, 48, 384 o 3072; este invierte 8 con det I = 768.
* Ninguno de los 400 contenidos tiene el grupo SU(3)₁³ × SU(3)₂⁴ a rango 14; 551D40AD725A tampoco. Ningún dato guardado que da número de
  fermiones da 358 salvo `a2-11-build`.
* **Límite:** es una comparación con lo guardado en este repositorio, no con la literatura.

## 3. Todas las elecciones (R7942)

`su3_7_embed.py`. Cada factor puede ser color (3 o 3̄), contener el SU(2) (2+1 o triplete) o ser neutro; Z queda fuera porque nada lo une
a otro factor. La hipercarga es real y se resuelve por casos, no en una rejilla. 1332 lecturas inequivalentes: 1093 dejan
exóticos de color netos, 207 no tienen dobletes de quark netos, 32 pasan a la hipercarga y ninguna búsqueda se cortó. Con seis dobletes netos
(7 lecturas) nunca hay hipercarga. **Toda solución tiene tres familias.**

Códigos: Y₁Y₂Y₃X₁X₂X₃; C color, c color conjugado, W débil, N neutro. En las rectas se dan los puntos donde aparecen neutros nuevos.

| lectura | (k₃, k₂, k_Y) | k_Y/k₂ | cargas fraccionarias | lo mínimo que deja D = 0 | D = F = 0 (cúbico) |
|---|---|---|---|---|---|
| **CNcNNW** | (2, 2, 10/3) | **5/3** | no | **Modelo Estándar** | **sí** (15 de 15 arranques) |
| NNNCNW (recta) | (2, 2, 10/3) | **5/3** | no | Modelo Estándar | sí, con 4 a 6 parejas Q de más |
| NWWNCN | (2, 2, 10/3) | **5/3** | no | Modelo Estándar | no hallado en 19 arranques |
| CNWWNN | (1, 3, 11/3) | 11/9 | no | Modelo Estándar | sí, una pareja Q de más |
| CNWNNN (recta) | (1, 1, 17/3) | 17/3 | no | Modelo Estándar | sí |
| CNNNNW (recta) | (1, 2, 14/3) | 7/3 | no | Modelo Estándar | sí |
| NNWCNN (recta) | (2, 1, 13/3) | 13/3 | no | Modelo Estándar | sí |
| NNWCNc | (4, 1, 5/3) | 5/3 | no | SU(3) débil × SU(3) × SU(3) (24) | — |
| CNNWNW, NNWNWC | (1, 4, 8/3), (2, 3, 7/3) | 2/3, 7/9 | no | queda un SU(2) más (15) | — |
| CNWNNc, CNNWNc | (3, 1, 3), (3, 2, 2) | 3, 1 | no | grupo de dimensión 18 y 20 | — |
| CNWNNN, CNNNNW en k_Y = 11/3, 8/3 | (1, 1), (1, 2) | 11/3, 4/3 | 124 escalares | queda una U(1) o más | — |

Las cargas se han leído solo en estados sin masa.

## 4. Direcciones planas (R7943, R7944)

**D (`su3_7_vacuum.py dflat`).** Para cada lectura se toman todas las componentes neutras con tensores explícitos y se baja, dentro de la órbita del
grupo complejo, al punto con D = 0. En un punto genérico el grupo que queda es el menor posible, así que el recuento **decide** la pregunta D
para esa lectura (argumento conocido, no formalizado; cuatro puntos al azar por lectura, |D| ≈ 10⁻¹⁶).

**F.** Términos cúbicos permitidos por simetría gauge, sectores y momento H: B₁B₂B₃; B₃P_iC; det E_i; P_iE_iF_i. A³ y D_i³ son
cero por simetría: hay un solo ejemplar de cada (3,3,3) y el producto de tres épsilon es antisimétrico. Los coeficientes son sorteados de orden
uno: **solo se usa que no sean cero, y eso no se ha calculado**. B₁B₂B₃ es sin girar; los demás son *argumento físico*.

**Punto genérico de CNcNNW** (`su3_7_fine.py`, escrito aparte con matrices 3×3 y no con el tensor del primer código): los dos coinciden en D y F a
10⁻¹⁶; tras cuatro pasos en 80 cifras V = 4·10⁻¹²⁶. Grupo SU(3)×SU(2)×U(1)_Y exacto. El rango da 12 direcciones planas complejas (escala incluida).

**Punto exacto y simple.** Con |A|² : |B₁|² : |B₁′|² : |D₂|² : |D₂′|² : |E₂|² : |F₂|² = 3 : 1 : 2 : 2 : 1 : 1 : 1 (una componente cada uno) se cumple D = 0 en
aritmética de enteros, queda solo el Modelo Estándar y ningún término cúbico se enciende. Las reglas de selección no dejan ningún término de F antes de **grado 8**. A
cambio deja más parejas (una Q, una uᶜ, seis d, seis e, quince L).

* Esa cuenta usa una simetría R discreta: girar 120° el primer plano derecho. Las cargas de los estados del sector g³ se dedujeron de una traza
  (módulo 1 para ese giro y 2 para el giro de los otros dos planos) y son *argumento físico*. Con las otras asignaciones posibles el primer término sería de
  grado 5 u 11; **sin usar la regla R, grado 4**. Con la regla y 30 000 sorteos, el máximo hallado es 8 (dos soportes); no hay protección a todo orden.
* En NNNCNW lo máximo es grado 4; en NWWNCN siempre hay un término cúbico. Son sorteos, no barridos completos.

## 5. Lo que ya se puede leer (lectura CNcNNW, punto genérico; R7945, R7946)

Quedan sin masa a orden cúbico: 3 Q, 3 uᶜ, 6 dᶜ + 3 D, 6 eᶜ + 3 E, 11 L + 8 H (9 + 6 y 15 + 12 en dos de los 15 puntos), 2 octetes, 1 triplete débil y 18 a 24 neutros.

| pregunta | respuesta | cómo |
|---|---|---|
| familias netas | 3 | derivado, dadas las elecciones; en esta lectura es la dimensión de SU(3)_X₂ |
| parejas Q y uᶜ de más | ninguna | calculado |
| pareja d D | sin masa a orden cúbico; permitida a grado 5: D₁D₃ · A B₃ E₂ | regla de selección |
| parejas e E y L H | hay términos cúbicos (B₃C P; B₁B₂B₃), que ya dan masa a parte; quedan 3 y 8 parejas (6 y 12 en dos puntos) | calculado |
| Yukawa del top | **cero a orden cúbico**; permitida a grado 5: D₁D₃B₂ · A E₂ | calculado; regla |
| Yukawa de abajo | mismo grado y misma forma (D₁D₃B₃ · A E₂): no distingue por reglas arriba de abajo ni L de H_d | regla |
| protón, dimensión 4 | QdL a grado 5; u d d y Q Q D no antes de grado 6 | regla |
| protón, dimensión 5 | QQQL y uude permitidos a grado 7 | regla: **no hay protección exacta** |
| hipercarga | k_Y/k₂ = 5/3 y k₃ = k₂ | derivado de la lectura; no es evidencia (R7691, R7693) |

«Permitido» no es «presente»: no se ha mirado la simetría de campos repetidos más allá de los cubos nulos ni ningún coeficiente. En NNNCNW la Yukawa del
top está permitida a grado 4, pero hay acoplos cúbicos QQD entre ligeros. En CNNNNW, NNWCNN, CNWNNN y CNWWNN el top tampoco aparece a orden cúbico.

| predicho por el modelo | elegido | desconocido |
|---|---|---|
| ausencia de anomalías, N = 1, ausencia de taquiones (R7926); tres familias en toda lectura con familias completas | red, giro, desplazamiento; color, débil e hipercarga (una de 12); el punto plano y qué rama; coeficientes cúbicos (sorteados) | fuerzas, masas, mezcla, neutrinos, escala m_S, F a órdenes altos, destino de las parejas, octetes y triplete |

**No doy «N elegidos contra M»:** no se ha calculado ninguna masa ni fuerza. De las trece comprobaciones solo se leen el grupo con tres familias y las cargas, que
pasan, y el protón, que no está protegido por simetría (su tamaño no se ha calculado).

## 6. Límites y desviaciones

* Motor, espectro y programas de un solo autor. El segundo código cubre el espectro sin masa y D y F del punto CNcNNW, no la invariancia modular.
* F: orden cúbico, coeficientes sorteados una vez. Que el punto genérico siga plano a grado 4 o más **no está comprobado**.
* «Sin parejas Q ni uᶜ» es del punto genérico; en puntos especiales aparecen.
* Los rangos y masas del punto refinado se contaron en doble precisión sobre el punto correcto a 80 cifras (hueco: 9·10⁻⁵ contra 4·10⁻¹⁵).
* D = 0 usa los seis SU(3) con materia; con P_Z = 0 el séptimo se cumple solo. Encender P_Z rompería solo Z.
* El punto refinado tiene singletes N sin masa a orden cúbico; no se ha contado cuáles son módulos (12) y cuáles podrían ser neutrinos.
* Se cubrieron: 12 lecturas (14 puntos de hipercarga), 3 a 19 arranques D = F = 0 por lectura, 90 000 sorteos de soportes en tres lecturas. En CNcNNW hay 8 soportes
  mínimos de cuatro bloques para D = 0; tres dan F = 0 cúbico y el Modelo Estándar: {A, B₁, C, F₂}, {A, B₁, D₂, F₂}, {A, B₃, D₂, F₂}.
* Durante unos minutos corrieron dos procesos míos a la vez, contra la regla de uno.

## 7. Registro propuesto (solo propuestas)

* **R7940** (numerical): *The massless spectrum of the SU(3)_1^3 x SU(3)_2^4 model (R7926) is reproduced without the engine by counting lattice vectors:
  56 vectors and 302 chiral fermions; two projection signs are fixed by anomaly cancellation, which selects one of six combinations.*
* **R7941** (numerical): *That model is not in the stored A2^3 class: its left action reverses 8 directions with det I = 768 and no stored content has its gauge group.*
* **R7942** (numerical): *With colour, weak SU(2) and hypercharge embedded in any way in SU(3)^7, diagonals included and Y real, exactly 12 choices (8 isolated, 4
  one-parameter lines) leave complete net families and nothing else chiral, and all of them have three families.*
* **R7943** (numerical): *Seven of these readings have D-flat vevs of massless fields that leave exactly SU(3) x SU(2) x U(1)_Y besides a hidden SU(3); in the other seven
  hypercharge points studied the smallest unbroken group is larger.*
* **R7944** (numerical): *With all allowed cubic terms (drawn coefficients) six of them have D = F = 0 points with the Standard Model group; for colour = diag(Y1, Y3bar),
  weak in X3, one is refined with a second code to V = 4e-126.*
* **R7945** (numerical): *At that point, levels (2, 2, 10/3), the massless coloured matter is one full D1 and one full D3 multiplet: exactly three Q and three u^c, three extra
  d pairs, two octets; the family index is the triplet of a gauged SU(3).*
* **R7946** (heuristic): *There the top Yukawa is absent at cubic order and first allowed at degree 5, and QQQL and uude are allowed at degree 7: no exact proton protection.*
* **R7947** (heuristic): *One exact D-flat point with squared vevs 3:1:2:2:1:1:1 has no F-term allowed below degree 8 if the discrete R charges derived here hold, and
  below degree 4 without them.*

Dependencias: R1120, R7926, R7927, R7691, R7693. R7927 sigue en pie; conviene anotar que la hipercarga de cada par es una recta, no dos puntos.

## 8. Paso siguiente exacto

1. **F a grado 4 y 5 en CNcNNW**: con todas las invariantes permitidas y coeficientes sorteados, ver si la rama genérica sobrevive y si dan masa a las tres parejas d (D₁D₃AB₃E₂)
   y a las e y L restantes. Es lo que decide si pasa de candidato a vacío.
2. Calcular los coeficientes cúbicos (det E_i, P E F, B₃ C P): basta saber que no son cero y sus signos relativos.
3. Rango de la matriz del top a grado 5: D₁ y D₃ llevan cada uno un índice de familia X₂ y E₂ y B₂ aportan los dos vectores; se espera rango 1 o 2 por cada H, es decir una familia pesada (*idea por comprobar*).
4. Segundo código para la invariancia modular del modelo.

Programas: `su3_7_check.py`, `su3_7_embed.py`, `su3_7_flat.py`, `su3_7_vacuum.py`, `su3_7_read.py`, `su3_7_allorders.py`, `su3_7_operators.py`, `su3_7_fine.py`, `su3_7_checks.py`. Datos: `data/su3_7_*`.

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `RULES.md`, `MANDATE.md`, el informe `a2-11-build.md` entero y sus programas, los registros R7690 a R7694 y
R7926 a R7928 y los últimos comentarios de #857. He ejecutado el lector guardado (`a2_11_read.py`) sobre el espectro guardado. A mano, y
antes de programar nada, he visto: con X₃ y todo conjugado los campos quirales son A = (3,3,3)_Y, tres B = (3,3,3)_X, C = (3̄,3̄,3̄)_X,
D_i = (3̄)_{Yi}(3̄,3̄)_{XjXk}, E_i = (3̄)_{Yi}(3)_{Xi}, F_i = (3)_{Yi}(3̄)_{Xi} y cuatro adjuntos (X₁, X₂, X₃, Z), y sus anomalías se cancelan.
No sé si hay dirección plana al Modelo Estándar.

1. **Comprobación independiente.** Programa propio que no importa el motor ni el espectro guardado: estados sin masa contados con vectores
   de la red (raíces, y vectores de norma 2, 1 y 1 en los sectores de g², g y g³), proyección con las fases de g. Lo que no se pueda
   derivar (signos globales de una proyección) se fija por la ausencia de anomalías y se dice. Luego: anomalías de los siete SU(3),
   niveles, 358 fermiones, hipercarga (2, 2, 10/3) y tres familias. **Si algo no coincide con R7926 o R7927, es lo primero del informe.**
2. **¿Nuevo?** Iguales si coinciden red, acción izquierda, giro derecho y contenido. Basta una diferencia invariante (número de
   vectores, rango, número de fermiones) para decir que son distintos. Si es uno ya guardado, se para aquí.
3. **Elecciones.** Color: SU(3) diagonal en cualquier subconjunto de factores, cada uno como 3 o 3̄. Débil: SU(2) diagonal, cada factor como
   2+1, como 3 o ausente. Hipercarga: cualquier elemento diagonal del conmutante, con valores **reales** (resolución exacta por casos, no
   una rejilla). Acierto: contenido quiral neto = N familias completas y nada más quiral bajo SU(3)×SU(2)×U(1)_Y. Se dan todos los N. El
   recorrido es exhaustivo dentro de esto; si se corta, se dice dónde.
4. **Direcciones planas.** Para cada elección: todas las componentes escalares sin masa neutras bajo SU(3)×SU(2)×U(1)_Y; D = 0 con los 56
   generadores; el grupo que queda se lee del rango de los generadores sobre los valores de campos. Éxito D: lo que queda es
   SU(3)×SU(2)×U(1)_Y × grupo bajo el que nada con carga del Modelo Estándar es quiral (oculto). Un SU(2)_R, una U(1) extra o una SU(3) débil sin
   romper **no** son éxito, y se dice cuál queda. Éxito F: además F = 0 con todos los términos cúbicos permitidos, coeficientes genéricos.
   Se distingue «F = 0 al orden cúbico» de «a todo orden». V se refina en precisión múltiple a V < 10⁻⁵⁰ antes de llamarlo cero.
5. **Lectura.** Solo lo calculado: familias, parejas extra y qué término les da masa, Yukawa del top a orden cúbico, protección exacta
   del protón, normalización de la hipercarga. Tabla predicho / elegido / desconocido. «N elegidos contra M» solo si está calculado.
6. Presupuesto cinco horas, un proceso. Un resultado negativo de una búsqueda se escribe como «cubierto hasta aquí»; solo se dice «no
   existe» si hay un argumento completo. Estados extra, niveles distintos o familias distintas de tres son preguntas abiertas.
