**Qué se ha construido:** la cuerda N153. Reúne por primera vez en esta línea: ninguna supercompañera, ningún taquión, tres familias limpias, la fuerza débil derecha *y* el escalar que la rompe. Con esa fuerza rota hacia 10¹⁰ GeV, las tres fuerzas medidas se juntan en la escala de la cuerda con un error del 1 al 2 % en el color, si los campos de más son pesados.
**Qué elección cambia:** la red *no* cambia; el encargo pedía otra. La cuenta a mano dice que el fallo no era de la red: la regla de profundidad es demasiado estricta por un solo escalón, y ese escalón lo cierra la fase del 3. Aquí el taquión se excluye por *fase*, no por profundidad.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, el porqué de los 51 casos, las 462 divisiones que sí sirven y la energía del vacío de estas cuerdas. Conocido: que una escala intermedia izquierda-derecha junta las fuerzas sin supersimetría ([arXiv:0903.4049](https://arxiv.org/abs/0903.4049), leído solo el resumen).

# build-lr10: la fuerza débil derecha a 10¹⁰ GeV

> **Nota (integración 108, 31 de diciembre).** N153 está *descartada*, y las otras 22 también: ver [build-wr](build-wr.md). El 1,3 % de este informe suponía pesados todos los campos de más, y eso es falso. Las fichas R17518, R17519 y R17522 están sustituidas por R17530.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17504 a R17506 y R17517 a R17536, solo propuestas. Un autor, sin lector. Programas: [build_lr10.py](../scripts/build_lr10.py) y [build_lr10_energy.py](../scripts/build_lr10_energy.py). Salida: [build_lr10.txt](../data/build_lr10.txt). Los 23 contenidos: [build_lr10.json](../data/build_lr10.json). Sin sorteos. Viene de [build-n138](build-n138.md).

## 1. Una página para el propietario

**Paso 1. Qué hacía falta.** Un escalar que rompa la fuerza derecha. Su parte visible da media vuelta de paridad R, y la oculta tiene que dar la otra media. La parte oculta es un vector de longitud² 2/3.

**Paso 2. Qué hace cada vector oculto.** Hay dos casos:

- si da *media* vuelta: aparece el escalar que rompe;
- si da vuelta *entera*: aparece una familia de más.

Lo que queremos es, por tanto, solo vectores de media vuelta y ninguno de vuelta entera.

**Paso 3. Por qué no salía ninguno.** Esos vectores ocupan sitio, y el hueco se hace menos profundo. En unidades de 1/36:

| Vectores ocultos | Mayor profundidad con débil derecha | Lo que pide la regla |
|---|---:|---:|
| ninguno | 72 | 72 |
| solo de media vuelta | **60** | 72 |

Se queda *un escalón* por debajo. Y 60/36 = 5/3 es justo la longitud² del taquión. Los 51 casos de tres familias eran casos sin escalar.

**Paso 4. La salida.** A 60, el taquión *puede* existir, pero no está obligado. Los vectores a esa distancia llevan una fase de tercios: 0, 1 o 2. La cuerda elige una de las tres. Si ningún vector tiene la elegida, no hay taquión.

El 3 trabaja dos veces: abre la puerta con el plano quieto y la puede cerrar con la fase.

**Paso 5. La lista completa a esa distancia.** 1953 cuerdas, tres fases cada una:

| | Espectros |
|---|---:|
| Total | 5859 |
| Tres familias limpias | 1578 |
| **De ellos, sin taquión y con el escalar** | **462** |

Son 23 contenidos distintos. Todos tienen un up y un down por componente de Higgs, y dos leptones iguales.

**Paso 6. El mejor, N153.** Es el único de los 23 en que las cargas sueltas son tercios que tres SU(3) ocultos pueden encerrar.

**Paso 7. Las fuerzas.** Un solo número libre, M_R:

| Campos ligeros | M_R | Al color le falta |
|---|---:|---:|
| Los conocidos, un Higgs y el escalar | 6 × 10⁹ GeV | **1,3 %** |
| Igual, con los dos Higgs que trae la fuerza derecha | 8 × 10⁹ GeV | 2,3 % |
| Con todos los Higgs y todos los escalares que rompen | 7 × 10⁸ GeV | 7 % |
| Con todos los campos de la cuerda | – | no se juntan |

**Paso 8. La energía del vacío.** Calculada a un lazo por primera vez para estas cuerdas:

  V = +0,0215 M_s⁴, en el punto simétrico.

Es positiva y cinco veces menor que la de M50 (+0,116). Empuja al dilatón y no lo sujeta.

**Veredicto: abierto.** N153 pasa todo lo que hacía caer a N138 y a N759. Lo que le falta:

- **Primera pega.** Nada en el nivel árbol fija M_R en 10¹⁰ GeV. Encender el escalar tiene un coste, porque D no se anula.
- **Segunda pega.** Con ese M_R, el camino más simple da neutrinos de unos 10 GeV, enormes.
- **Tercera pega.** Los campos de más tienen que hacerse pesados, y no he comprobado que puedan.

## 2. El cálculo

### 2.1 La condición, a mano y contada · symbolic y numerical

El escalar que rompe solo puede vivir en el sector t, el que gira los tres planos: en w, wt y wtt no hay ningún vector neutro con carga derecha en las 153 cuerdas de la regla (`where`). Allí la parte visible tiene norma 48/36 y la oculta, 24/36.

Combinaciones por número de vectores ocultos (escalar, fermión) y profundidad de la puerta menos profunda, con el primer bloque de profundidad 20:

| (escalar, fermión) | 72 | 60 | 48 |
|---|---:|---:|---:|
| (0, 0): los 51 casos de N138 y sus hermanas | 53 | 4214 | 33012 |
| (1, 0) | **0** | 1665 | 11664 |
| (3, 0) | **0** | 288 | 1080 |
| (2, 1): el tipo de N119 | 6 | 1410 | 4788 |

El primer bloque SU(6) de profundidad 28 tiene 12/36 más, y por eso allí sí cabía con la regla: es N759. Lo que falla es profundidad *visible*, no la red oculta. Enumerado; no es un teorema para otras redes.

### 2.2 Las otras redes

| Red | Lo que dice la condición |
|---|---|
| E8 + E8 + E6*, dos giros de orden tres | cumple, con la puerta a 5/3 cerrada por fase |
| N(E6⁴), N(D4⁶), N(A5⁴D4) con el giro 1/6 | una puerta de 5/3 en vez de tres; sus listas guardadas no sirven, porque se hicieron con hipercargas sin parte de fuerza derecha |
| N(A11 D7 E6), A17 E7, N(A8³) | no mirado |

No he calculado en ninguna otra red. Queda como *open* si alguna cumple la regla estricta.

### 2.3 Cierre por fase · numerical, exacto en cada cuerda

En N153 la puerta w está vacía. Las puertas wt y wtt tienen 6 vectores cada una, con fases 2 y 1. La cuerda usa la fase 0. Con las otras dos fases salen 6 taquiones.

Es un cierre *exacto* en el punto simétrico, pero más débil que la profundidad. Hay que mirar cada cuerda, y no protege al mover los campos: la longitud del vector cambia y la fase no, así que el taquión sigue ausente mientras se conserve ese número de tercios. Eso último es un argumento, no un cálculo.

No he buscado más lejos, a 48 o menos, porque allí caben muchos más vectores de norma 5/3.

### 2.4 N153 · numerical

- **Grupo:** color × débil × débil derecha, tres SU(3) ocultos, dos SU(2) ocultos, diez U(1).
- **Fermiones:** tres familias, más pares: 4 de d, 8 de L y H, 1 de e, y pares con tercios (también tres pares con color).
- **Escalares:** 3 H, 8 L, 5 e, 5 d, 3 d*, 2 Q, 2 u, 93 neutros. Entre ellos, 5 que rompen la fuerza derecha.
- **Hipercarga:** la usual, k_Y = 5/3. **Copias:** 54 espectros.
- **Anomalías:** suma cúbica nula hasta 10⁻¹³.
- **Encierro:** sin escalares, b = 2,3, 1 y 1 en los tres SU(3); con todos los campos, −1. Solo encierran a tiempo si sus campos de más se hacen pesados.

### 2.5 D = 0 · numerical

En las 462, ninguna solución de D = 0 enciende el escalar: falta su conjugado. M_R depende de una masa² a un lazo que no está calculada. Su tamaño natural sería una o dos potencias de diez por debajo de la cuerda, no siete.

### 2.6 Neutrinos, una línea · heuristic

El escalar es un doblete, así que la masa del neutrino derecho sale a segundo orden: M_R² ÷ M_s ≈ 600 GeV. La fuerza derecha da al neutrino de la familia pesada la misma masa directa que al up de su Higgs, unos 95 GeV. Entonces 95² ÷ 600 ≈ 15 GeV. Para 0,05 eV haría falta un neutrino derecho de 2 × 10¹⁴ GeV, o un acoplo directo cien mil veces menor. *Este M_R no es el que gusta a los neutrinos.*

### 2.7 El top, una línea

La cuerda trae el Higgs del up y el del down juntos en un bidoblete, con el mismo acoplo. Con los dos ligeros el top baja de 192 a unos 184 a 187 GeV (tabla `bare` de build-topbottom, sin M_R), aún un 7 a 8 % alto. Una mezcla de los tres bidobletes podría bajarlo más, pero sería elegir un número.

### 2.8 La energía del vacío · numerical

El programa suma los 243 pares (espacio, tiempo) que no se anulan. Controles:

| Control | Resultado |
|---|---|
| Invariancia al cambiar τ por −1/τ | igual hasta 10⁻⁶ |
| Constantes halladas por caminos distintos | coinciden hasta 10⁻⁵ |
| Bosones menos fermiones sin masa | −285 y acercándose; contados aparte, −288 |
| Las otras dos fases | crece como pide un taquión; hay 6 |

Las fases de los pares que no se alcanzan desde el sector sin girar se han elegido para reproducir ese −288. V = +0,0215 M_s⁴, en la misma unidad que M50, y no cambia en la tercera cifra con otra malla. La parte sin masa sola daría +0,051; los niveles con masa quitan más de la mitad.

## 3. Elegido frente a reproducido

| Elegido | Reproducido sin pedirlo |
|---|---|
| La red, los dos giros, la paridad R | Tres familias limpias (1578 de 5859) |
| Vectores ocultos solo de media vuelta | Sin taquión (462 de esos 1578) |
| Una fase entre tres | Un up por componente de Higgs |
| M_R y qué campos quedan ligeros | El encuentro del color, al 1 a 2 % |

## 4. Límites

- El encuentro al 1 % *supone* que todos los campos de más pesan como la cuerda. Es una elección, no un resultado de N153. La hace también cualquier modelo con esos campos ligeros.
- Un lazo, sin umbrales de la cuerda.
- La energía es la del punto simétrico, con el dilatón sin fijar.
- El potencial de los escalares no está calculado.

**Corrección (31 de diciembre de 2026, de [build-wr](build-wr.md)).** N153 y los otros 22 contenidos quedan *descartados*. Sus campos de más están repartidos entre dos etiquetas que nunca se emparejan, y doce dobletes de N153 no pueden pesar. El supuesto «todos los campos de más son pesados» es, pues, falso. La masa² del escalar que rompe no es una segunda derivada de V, porque vive en un sector girado. Y los neutrinos de unos 10 GeV solo salían por no contar sus compañeros.

## 5. Fichas propuestas (títulos en inglés)

| ID | Título | Estado |
|---|---|---|
| R17504 | Hidden vectors of norm 2/3 in the class t: half a turn gives the W_R breaker, a whole turn gives an extra family | numerical |
| R17505 | With our forces and SU(2)_R on E8 + E8 + E6*, breakers without extra families reach depth 60/36, one step short of the rule | numerical |
| R17506 | At depth 60/36 the tachyon can be closed by the order-three phase of the norm 5/3 vectors | numerical |
| R17517 | Complete list at that depth: 1953 strings, 5859 spectra, 462 clean, tachyon-free and breakable, 23 contents | numerical |
| R17518 | N153: no superpartners, no tachyon, three clean families, SU(2)_R with its breaker, thirds confinable | numerical |
| R17519 | N153 with the known particles, one Higgs and one breaker: forces meet within 1.3 % in colour for M_R = 6e9 GeV | numerical |
| R17520 | None of the 462 has D = 0 with the breaker on | numerical |
| R17521 | One-loop vacuum energy of N153 at the symmetric point: +0.0215 in units of M_s⁴ | numerical |
| R17522 | A doublet breaker at 1e10 GeV gives a heavy-family neutrino near 10 GeV by the simplest route | heuristic |

R17523 a R17536 quedan libres.

## 6. Siguiente paso exacto

Calcular la masa² a un lazo de los cinco escalares que rompen en N153, con el mismo programa de energía: es la segunda derivada de V al encenderlos. Si es negativa, la fuerza derecha se rompe sola y M_R queda fijada. Si es positiva en todos, N153 cae.

**Mapa**

| Modelo | Estado |
|---|---|
| N153 | abierto: falta que M_R salga de la cuerda, y los neutrinos |
| Los otros 22 contenidos | en reserva: cargas sueltas sin encerrar |
| N759 | abierto: las fuerzas fallan un 17 % |
| N138 | apartado: su fuerza derecha no se puede romper |

**Corrección, 31 de diciembre de 2026 (build-deep, R17581).** El hueco calculado aquí para el campo que rompe la débil derecha vale solo para la primera traslación E6 × SU(3) con el cierre de familias de build-notachyon. Con otras traslaciones, el bloque con débil derecha llega a 26, 30 y 30 en vez de 20, y el campo que rompe puede vivir en ese bloque sin gastar profundidad oculta. Ver [build-deep](build-deep.md).
