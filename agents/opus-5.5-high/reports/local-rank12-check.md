# Comprobación independiente de la lectura 0 de rank12-order2

Tarea `rank12-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6830 a R6839.

## Resultado

**El modelo aguanta en los cuatro primeros puntos, en las cinco lecturas (0, 4, 5, 8 y 12).** Todas usan la misma red y el mismo h, así que el
espectro es uno solo; cambia la inmersión de color, débil e hipercarga. En el término cúbico hay dos cosas nuevas:

- Lo permiten la lectura 12 **y también la 5**; las lecturas 0, 4 y 8 no. En 12 y 5 no solo lo permiten las cargas: el acoplo existe.
- **Aviso:** el único uᶜ que entra en ese acoplo se lo come casi entero la rotura en un punto D-plano cualquiera (queda del 0.5 % al 58 %). Hay que
  apagar una dirección de singletes para conservarlo. Ese punto existe: D = 0, 12 generadores y el uᶜ entero.

| Punto | Lectura 0 | Lectura 12 |
|---|---|---|
| 1. Espectro, N = 1, sin taquiones, anomalías, rango 18 | aguanta | aguanta (el mismo) |
| 2. Niveles (2, 2, 10/3), tres familias netas, cargas enteras | aguanta | aguanta |
| 3. D = 0 y quedan 12 generadores | aguanta | aguanta |
| 4. Recuento de extras | aguanta, igual que el suyo | igual |
| 5. Término cúbico Q uᶜ H_u | no existe | existe, rango 1, con el aviso |

Pares extra, antes de la rotura → después de quitar los campos comidos:

| Lectura | Q | u | d | L | e | octetes | tripletes | singletes |
|---|---|---|---|---|---|---|---|---|
| 0 y 8 | 0 → 0 | 3 → 3 | 12 → 12 | 15 → 11 | 10 → 7 | 3 → 2 | 2 → 1 | 129 → 108 |
| 4 | 4 → 3 | 0 → 0 | 5 → 5 | 14 → 14 | 12 → 8 | 2 → 1 | 4 → 3 | 143 → 120 |
| 5 y 12 | 2 → 2 | 2 → 1 | 7 → 6 | 23 → 22 | 4 → 1 | 2 → 1 | 3 → 2 | 126 → 105 |

L incluye el par de Higgs. Hay además dos campos sin ninguna carga (de los osciladores izquierdos girados); la otra tarea los suma a los
singletes. No hay sextetes, cargas fraccionarias ni otras representaciones. 5 y 12 (y 0 y 8) tienen el mismo contenido; no he probado que sean equivalentes.

## Punto por punto

1. **Espectro** (`numerical`, `scripts/rank12_check_spectrum.py`). Los datos son lo que dicen ser: Γ par, unimodular, (22, 6); θ de orden 6, isometría de cada
   lado; I de rango 18 y det 3. Los 36 caminos de S y T que cierran dan el mismo coeficiente (error 3e-12); con h² cambiado en 1/9 discrepan en 16. Puntos
   fijos 3, 9 y 2. Multiplicidades enteras no negativas. Un gravitino por helicidad, ninguno torcido; ninguna energía derecha negativa. Bosones y fermiones
   coinciden carga a carga. Grupo de nivel 1: SU(2)² × SU(3)⁴ × SU(5) × U(1)⁴, 48 vectores cargados y 18 neutros: **el rango verdadero es 18**. Hay 374 campos
   zurdos cargados (162, 45, 126, 41 en U, T1, T2, T3). El tensor cúbico de las 18 cargas es el de Green-Schwarz (error 2e-14; 0.49 si se quita un campo).
2. **Inmersión** (enteros exactos). Y anula cada raíz de cada mitad por separado. F ∈ I y F·h = 2 (lecturas 0, 4, 5) o -1 (8, 12). Todo momento está en
   I* + k h, así que F·p es entero **también para los estados masivos** de todos los sectores.
3. **Rotura** (`numerical`, `scripts/rank12_check_breaking.py`). El peor valor de D es 8e-15 de |T|, con el término de Fayet-Iliopoulos y su signo; Tr Y = 0. La derivada
   de las D tiene rango máximo (21, 23, 21, 21, 21), así que hay una solución exacta al lado. Álgebra sin romper: 12. El menor valor singular no nulo va de 2.5e-3 a
   4.2e-2, frente a 1e-16 en los nulos. Vevs en `data/rank12_check_vevs.json`; los de 5 y 12 son los que conservan el uᶜ.
4. **Extras.** Tabla de arriba: coinciden con los de `rank12-order2`, contados con otro código.
5. **Arriba.** En 5 y 12 hay ocho ternas con carga total nula, todas sin torcer. Cuatro cumplen además el momento H, un campo por plano, y también se anula la suma del
   momento izquierdo completo (rango 22): son acoplos de gauge del modelo sin torcer, no solo permitidos. Entran cuatro Q, un solo uᶜ y cuatro H_u: una
   familia pesada y las otras a cero a este orden. La otra cuenta no pedía el momento H; la mitad de sus ternas no valen.
   El uᶜ comido: el generador roto con las cargas de uᶜ apunta casi por completo a ese campo. Queda 0.0518 en el primer punto de la lectura 12 y de 0.016 a
   0.58 en otros seis; en la lectura 5, de 0.005 a 0.24. Es el peso; el acoplo se reduce como su raíz.

## Límites

- La red, h y las inmersiones vienen de `local-rank12-order2` (e192596a). Prueba que el modelo existe, no la muestra de 1467 lecturas ni lo del rango 12.
- El método de `det192-check` **no se podía copiar tal cual**: allí la parte derecha era E6 y aquí tiene det 27, y aquí hay un giro izquierdo de orden 3. La órbita de
  θ³ se ha rehecho. Se reutilizan de allí los vectores cortos, los modos derechos y la descomposición en representaciones; la LLL es del repositorio.
- No se ha mirado: F = 0, qué H_u queda ligero, si el uᶜ se mezcla con su pareja, fuerzas, protón. El punto que conserva el uᶜ es una elección, no un resultado de la dinámica.
- Memoria máxima 114 MB; unos 15 s.

## Propuestas (`numerical`)

- R6830: Independent check: the rank-18 order-2 neighbour of E4B found by rank12-order2 is modular invariant, N = 1, free of tachyons and anomalies, true rank 18, with
  exactly three net families at levels (2, 2, 10/3) and integral charges at every mass level (readings 0, 4, 5, 8, 12).
- R6831: In these five readings D-flat singlet vevs, Fayet-Iliopoulos term included, leave exactly SU(3) x SU(2) x U(1)_Y; extras after the breaking (table above).
- R6832: Readings 5 and 12 have an untwisted cubic coupling Q u^c H_u of rank one; readings 0, 4 and 8 have none. Its only u^c is mostly eaten at a generic D-flat
  point and survives whole on a D-flat locus with one singlet direction switched off.

No contradice ningún resultado del registro que yo conozca.

**Siguiente paso:** fuerzas con el contenido de la lectura 12 después de la rotura, y F = 0 con esa dirección de singletes apagada.

## Criterio de aceptación (escrito y subido antes de calcular)

De `local-rank12-order2` (e192596a) se toman solo los datos del modelo: la red de Narain Γ (28 vectores, partes izquierda y derecha), el giro θ,
el desplazamiento h y la inmersión (raíces de las dos mitades de color y débil, y F). Se comprueba que esos datos son lo que dicen ser
(Γ par, unimodular, (22, 6); θ isometría que respeta izquierda y derecha). Todo lo demás sale de código propio.

1. **Espectro.** Z[k,n] sale de Z[0,n] con S y T en los seis sectores, clase a clase. Vale si todos los caminos que cierran dan los mismos
   coeficientes, si estropear h² los hace discrepar, si las multiplicidades son enteras no negativas, hay un gravitino por helicidad, ningún
   estado de masa al cuadrado negativa, bosones igual a fermiones carga a carga, rango 18 sin bosones de gauge neutros de más, y el tensor
   cúbico completo (18 x 18 x 18) es el de Green-Schwarz.
2. **Inmersión.** Vale si Y anula por separado cada raíz de cada mitad, los niveles son (2, 2, 10/3), el contenido neto es 3 (Q, u, d, L, e) y
   nada más, F está en I y F.h es entero (carga entera en todos los niveles de masa y sectores).
3. **Rotura.** Vale si hay un vev explícito de singletes con las D de todos los generadores nulas, Fayet-Iliopoulos y su signo incluidos, con
   álgebra sin romper de dimensión 12 y con la derivada de las D de rango máximo (así hay una solución exacta al lado).
4. **Extras.** Se cuentan antes de la rotura y después de quitar los multipletes que se comen los generadores rotos.
5. **Arriba.** Se listan los términos Q u^c H_u que permiten las 18 cargas, los sectores y el momento H. Es condición necesaria, no suficiente.

Cada punto se declara: aguanta, se rompe o no decidido. No se miran F = 0, valores de los Yukawas ni fuerzas.
