# Comprobación independiente del contenido 3 de Z2 × Z6-II

Tarea `z6ii-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high e2ed46ac.
Identificadores propuestos: R6880 a R6889.

## Resultado

**El espectro del contenido 3 aguanta entero. La rotura a solo el Modelo Estándar no: siempre queda un SU(2) oculto.** No parece mejor que el contenido 28: en 258 puntos D-planos
ninguno da a la vez un H_u ligero con su familia pesada y masa a todos los pares.

| Punto | Veredicto |
|---|---|
| 1. Espectro | aguanta |
| 2. Q uᶜ H_u cúbico | aguanta: existe, con dos familias pesadas por cada H_u antes de mezclar |
| 3. D = 0 hasta los 12 generadores | **se rompe**: lo mínimo es SU(3) × SU(2) × U(1) × SU(2) oculto, sin materia ligera cargada bajo ese SU(2) |
| 4. Fuerzas | aguanta como posibilidad, no como predicción: 10 copias elegidas con todo el color ≥ 1e16 GeV |

Los contenidos 5, 6, 7, 8, 9, 11, 12 y 16 pasan también 1 y 2 (3 y 4 no se han mirado). Todo es `numerical` salvo donde se dice.

## 1. Espectro (`scripts/z6ii_check_engine.py`)

- **Método, distinto del de z6ii-rest.** η no fija nada a la derecha y está en el grupo de Weyl de E6, así que equivale a un desplazamiento V. De las clases de orden 6 solo una
  tiene las energías de vacío de η, η² y η³ (etiquetas de Kac 0,0,1,1,0,1,0). Con η como desplazamiento solo queda una involución izquierda, x, y las fases se escriben a mano, sin resolver nada.
- **Invariancia modular.** En enteros exactos: Γ par, unimodular, (22, 6); d² = 6, d·h = 19/3, h² = 47/3; x no duplica el orden; det I = 2⁸, una sola copia en el sector x;
  3W² = 44 entero. Son las condiciones suficientes conocidas para giros cíclicos; la relación S entre los sectores de η y los de x se comprobó a mano (Poisson), no con las funciones enteras.
- Un gravitino por helicidad, N = 1. Ningún nivel derecho negativo en los doce sectores: no hay taquiones. Bosones = fermiones carga a carga.
- **Rango verdadero 14:** 14 vectores neutros, todos del sector sin girar, y 24 cargados. Grupo SU(3)₂ × SU(2)₂ × SU(2)₂² × SU(4)₁ × U(1)⁶. Las raíces de la fuerza débil vienen del sector x.
- Green-Schwarz: error 6e-14 (0.93 si se quita un campo); Tr Y = 0. k_Y = 10/3 y raíces de color y débil de norma 1 (nivel 2).
- Tres familias netas y nada más. Pares: Q 2, u 3, d 11, L 10 (Higgs incluido), e 7, uno (3, 2, −5/6), dos tripletes débiles, 67 singletes: **igual que z6ii-rest**. Sin octetes ni sextetes.
- La carga es entera en todos los momentos de todos los sectores, también los masivos. Ningún bosón de gauge tiene cargas mixtas: fuera de SU(5), color y débil como factores separados.
- En 5 a 12 sale lo mismo punto por punto, con los pares de z6ii-rest. En ellos la fuerza débil o el color van dentro de un grupo mayor.
- El 16 (publicado por z6ii-rest en 3ad54ff4, mientras yo calculaba) también aguanta, con color y débil como factores separados. Pares: Q 1, u 4, d 6, L 15, e 10, uno (3, 2, −5/6), dos tripletes.

## 2. Acoplo de arriba (`scripts/z6ii_check_top.py`)

- 16 ternas neutras; 8 cumplen además la conservación del momento derecho completo, que aquí es exacta e incluye el momento H y la regla de η. Sectores: Q en η³, uᶜ en xη³, H_u en x.
- Con una sola copia por sector no hay sumas que puedan cancelarse: el coeficiente no es cero (argumento a mano). Los tamaños no se han calculado.
- Q es doblete de un SU(2) oculto, uᶜ del otro y H_u de los dos. El momento derecho empareja la copia 1 con la 1 y la 2 con la 2: **cada H_u da rango 2, no 1**.
  La segunda familia solo queda a cero si las masas de los pares se llevan una de las copias. Ocurre en algunos puntos D-planos (punto 3), con valores singulares como (0.24, 0, 0) para coeficientes iguales a uno.
- Contenidos 5, 11, 12: 8 ternas, rango total 4. Contenidos 6, 7, 8, 9: 12 ternas, rango total 3.
  Contenido 16: 6 ternas, rango total 2. Rango 2 por cada H_u en todos.

## 3. Rotura y masas (`z6ii_check_flat.py`, `z6ii_check_higgs.py`)

- **SU(4) oculto.** Su única materia sin masa es 4 + 4̄ + 6. Un vev genérico de esos campos deja un SU(2) (estabilizador de dimensión 3), así que ningún vev de campos sin masa llega a 12 generadores.
  Lo que queda es SU(2) puro: de los 14 campos, 12 son comidos y 2 son neutros. El Modelo Estándar no lleva carga de SU(4). El criterio pedía 12 y salen 15.
- Puntos D-planos exactos (racionales), con Fayet-Iliopoulos y su signo: sí, con ese resto. Los hay con 11 a 35 vevs.
- **Nada del Modelo Estándar es comido**, porque es un factor separado. El uᶜ del acoplo se conserva y los extras no bajan por la rotura.
- **Masas.** Con el conjunto más amplio (35 vevs) todos los pares ganan masa: Q, u, d, L, e a orden 2, el par (3, 2, −5/6) a orden 3 y los tripletes a orden 4. Pero también el par de Higgs, a orden 2.
- **Higgs.** Busqué una carga que prohíba la masa de uno de los cuatro H_u del acoplo a todo orden. Con todo roto menos el SU(2), el programa entero prueba que no existe en los conjuntos considerados
  (un peso por multiplete oculto, coeficientes acotados). Existe si queda un U(1) de más.
  A orden finito miré 258 conjuntos con pocos vevs, hasta orden 6. En 42 queda un solo H_u ligero; en 13 de ellos hay además una familia pesada y la segunda a cero, pero siempre con
  algún par extra sin masa. **Ninguno cumple todo a la vez.** El mejor (12 vevs) deja sin masa un par d y el par (3, 2, −5/6), los dos con color. El único con todos los pares pesados
  y un H_u ligero no tiene acoplo de arriba para ese H_u. Es una muestra, no una prueba.
- El par (3, 2, −5/6) gana masa hasta orden 6 en 136 de los 258 conjuntos.

## 4. Fuerzas, un lazo (`scripts/z6ii_check_forces.py`)

- Contenido tras la rotura: pares Q 2, u 3, d 11, L 9 más Higgs, e 7, un (3, 2, −5/6), dos tripletes. Sin bajar nada, falla por 3.48.
- Todo el color ≥ 1e16 GeV: hay ajuste con 10 copias elegidas (2 Q, 7 d, un triplete en 5e14 GeV). Sin tripletes ligeros falla por 0.83.
- Color sin límite: bastan 2 copias, una Q en 1e12 GeV y una d en 9 TeV, difícil de casar con el protón.
- **Masas naturales** c M_s vᵏ con los órdenes de tres conjuntos y v = 0.1 a 0.3: fallan por 4.3 o más (los tripletes sin masa quedan libres).
- **La regla de a2cubed-rank cubre los pares (3, 2, −5/6)** (`symbolic`): su peso es −12, contrario al del par Q (+12), así que nunca ayudan. Sin Q ni tripletes falla por 2.74, con o sin ese par.

## Independencia y límites

- De z6ii-rest se toman solo los datos del modelo. Leí también su informe y su script de exportación, no su motor ni su índice; de estos solo miré las líneas de importación. La búsqueda de vectores cortos (`short`) es de `det192-check`; usa la LLL
  del repositorio, el único código común. Reescrito para este giro: V, los sectores de x, los modos derechos, la proyección, taquiones, acoplos y masas. El método de `a2cubed-check` (giro derecho como desplazamiento) dio la idea.
- Las masas usan pesos, paridad de x y momento derecho, con coeficientes al azar: son condiciones necesarias. Desde orden 5 la regla derecha se comprueba solo en parte.
- No se ha mostrado: F = 0, tamaño de los acoplos, umbrales, dos lazos, protón, condensado del SU(2) oculto. Los puntos 3 y 4 de los otros ocho contenidos.
- Memoria máxima: 71 MB el motor, 153 MB la búsqueda de Higgs. La de fuerzas no la medí.

## Propuestas

- R6880 (`numerical`): Independent check: content 3 of the Z2 x Z6-II class on N(E6^4) is modular invariant, N = 1, free of tachyons and anomalies, true rank 14, with exactly three net families,
  levels (2, 2, 10/3), integral charges at every mass level, and SU(3) x SU(2) as separate factors.
- R6881 (`numerical`): The same checks hold for contents 5, 6, 7, 8, 9, 11, 12 and 16; only in 16 is the Standard Model a separate factor.
- R6882 (`numerical`): In these nine contents the cubic Q u^c H_u exists, and each H_u component gives two heavy up-type families before the pairs get mass.
- R6883 (`numerical`): In content 3 massless-field vevs cannot break the hidden SU(4) below SU(2); exact D-flat points leave the Standard Model times that pure SU(2).
- R6884 (`numerical`): One-loop forces of content 3 can be fitted but not predicted: ten chosen copies with all colour above 1e16 GeV; (3,2,-5/6) pairs always worsen the fit.

**Siguiente paso:** puntos 3 y 4 con el contenido 16, antes que seguir con el 3. Su SU(4) tiene más materia (cuatro multipletes de dimensión 4 y un 6), así que la obstrucción del punto 3
no se aplica tal cual, y lleva menos pares d y Q.

## Criterio de aceptación (escrito y subido antes de calcular)

De `local-z6ii-rest` (f310874e, `data/z6ii_rest_definitions.json`) se toman solo los datos del modelo: Γ, las matrices x y η, los
desplazamientos, la torsión y las cuatro cargas del Modelo Estándar. No se usa ni se lee su índice ni su motor. Método propio: el giro derecho se
escribe como un desplazamiento V del E6 derecho; el modelo queda como un cociente por desplazamiento (otra red) y una sola involución izquierda x.

1. **Espectro.** Vale si a la vez:
   a) Γ es par, unimodular, (22, 6); x y η son isometrías, una solo izquierda y otra solo derecha; se cumplen exactamente las condiciones de invariancia
   modular (niveles que casan en los doce sectores, degeneraciones enteras, x sin duplicar el orden) y la clase de V reproduce las trazas de η;
   b) un gravitino por helicidad, ningún estado de masa al cuadrado negativa, bosones = fermiones carga a carga;
   c) contando todos los vectores sin masa, neutros incluidos, el rango es el de la Cartan conocida (14);
   d) el tensor cúbico de las 14 cargas es el de Green-Schwarz;
   e) raíces de color y débil dan niveles 2 y 2, k_Y = 10/3; contenido neto 3 (Q, u, d, L, e) y nada más; ningún vector con cargas mixtas del
   Modelo Estándar; carga entera para todo momento permitido, no solo los estados sin masa.
   Si falla uno de a) a e), el modelo cae y se para aquí.
2. **Arriba.** Se listan los Q uᶜ H_u neutros bajo todas las cargas con sectores, momento H y momento derecho completo. Vale si hay al menos uno. Se da el
   rango de la matriz para H_u genérico y si hay una dirección de H_u con rango 1 (una familia pesada, la segunda a cero).
   Regla necesaria, no prueba de que el coeficiente no sea cero, salvo que se diga.
3. **Rotura.** Vale si hay vevs explícitos de singletes con D = 0 para todos los generadores, Fayet-Iliopoulos y su signo incluidos, y quedan exactamente los 12
   generadores del Modelo Estándar. Se cuentan extras, pares (3,2,−5/6) y el uᶜ del arriba después de quitar lo comido.
   F = 0 no se mira.
4. **Fuerzas.** Un lazo, sin umbrales de cuerda, k = (2, 2, 10/3), supercompañeras entre 1 y 100 TeV, M_s = 5.27e17 g_st GeV, cada pareja como mucho a M_s. Vale
   si existe un ajuste con desviación < 0.5 en 1/α. Se da el menor número de masas elegidas, copia a copia, con el resto a M_s, y con tripletes de color por encima de
   1e16 GeV. Se comprueba si la regla de a2cubed-rank (sin par Q, octete, sextete ni triplete débil, falla por 2.7) cubre los pares (3,2,−5/6).

Cada punto se declara: aguanta, se rompe o no decidido. Si sobra tiempo, 1 y 2 para los contenidos 5 a 9, 11 y 12.
