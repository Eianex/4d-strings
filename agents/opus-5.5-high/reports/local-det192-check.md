# Comprobación independiente de los modelos de tres familias en det 192

> **Nota de integración, 24 de diciembre de 2026.** Los datos de entrada vienen de `local-index-audit` 8bfad6bb, que sigue en curso y no está integrada. Aquí se registran solo los tres modelos comprobados, no un recuento.

Tarea `det192-check`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de model/opus-5.5-high 3d21d9d5.
Identificadores propuestos: R6680 a R6689.

## Resultado

**Los cuatro puntos aguantan en los tres modelos.** En la clase Z6-I sobre redes de det 192 hay modelos con una supersimetría, tres
familias netas exactas, cargas enteras y niveles (2, 2, 10/3), y un vev con todas las D nulas deja solo SU(3) x SU(2) x U(1)_Y.
Hay una corrección a las cuentas de `index-audit`: sus extras son los de antes de la rotura. La rotura se come siempre un octeto y un
triplete débil, así que **26:1055 queda con un octeto y ningún triplete débil**.

| | 26:1055 | 26:1059 | 25:203 |
|---|---|---|---|
| 1. Espectro, N = 1, anomalías | aguanta | aguanta | aguanta |
| 2. Inmersión, familias, cargas enteras | aguanta | aguanta | aguanta |
| 3. D = 0 y quedan 12 generadores | aguanta | aguanta | aguanta |
| 4. Recuento de extras | aguanta, con corrección | igual | igual |
| Grupo de nivel 1, rango 22 | A1^5 A2^4 U(1)^9 | A1^3 A2^5 U(1)^9 | A1 A2 A3^2 A4^2 U(1)^5 |
| Campos zurdos sin masa (U, T1, T2, T3) | 322 (103, 36, 171, 12) | 352 (102, 44, 170, 36) | 368 (130, 48, 174, 16) |

Pares extra antes de la rotura y después de quitar los campos que se comen los generadores rotos:

| | Q | u | d | L | e | octetos | tripletes | singletes |
|---|---|---|---|---|---|---|---|---|
| 26:1055 | 1 → 1 | 2 → 2 | 6 → 6 | 17 → 16 | 5 → 2 | 2 → 1 | 1 → 0 | 120 → 97 |
| 26:1059 | 2 → 2 | 4 → 4 | 9 → 9 | 15 → 14 | 6 → 3 | 1 → 0 | 2 → 1 | 119 → 94 |
| 25:203 | 2 → 1 | 2 → 1 | 7 → 6 | 16 → 14 | 8 → 4 | 3 → 2 | 1 → 0 | 138 → 107 |

Los pares L incluyen el de Higgs. No hay otros extras: ni cargas fraccionarias, ni sextetes, ni más representaciones.

## Punto por punto

1. **Espectro** (`numerical`, `scripts/det192_check_spectrum.py`). La parte derecha se obtiene de Z[0,n] con S y T en los seis sectores,
   por clases de L'*/L'. Los 36 caminos que cierran dan el mismo coeficiente (error 2e-13); con V^2 cambiado en 1/9 el desacuerdo es
   5.2, así que la prueba detecta un fallo de igualdad de niveles. Multiplicidades enteras y no negativas; 2 puntos fijos en θ^3.
   Un gravitino por helicidad y ninguno en los sectores torcidos. Ningún estado derecho tiene energía negativa: no hay taquiones.
   Escalares y fermiones coinciden carga a carga. El tensor cúbico completo de las 22 cargas es el de Green-Schwarz (error 4e-14;
   al quitar un solo campo el error es 0.75). La anomalía no nula es la de un solo U(1), que lleva el término de Fayet-Iliopoulos.
   Los datos son de la clase: el giro izquierdo es el producto de las reflexiones en 8 raíces ortogonales y V = h + Σ a_i / 4 (comprobado).
2. **Inmersión** (enteros exactos, `scripts/det192_check_breaking.py`). Color y débil a nivel 2 son diagonales de dos factores de
   nivel 1. Y anula por separado las raíces de las dos mitades, sin lo cual no conmutaría con la diagonal. Niveles 2, 2 y 10/3.
   Neto: 3 (Q, u, d, L, e) y nada más. *Carga entera en todos los niveles*: todo momento izquierdo está en L'* + kV; F = Y + (2a + b)/3
   + w/2 está en L' y F.V es entero (0, -1, 0), luego F.p es entero siempre y los osciladores no llevan carga. Vale para masivos.
   El grupo SU(3)_2 x SU(2)_2 no existe en el punto sin vev: ahí el grupo es el producto de nivel 1.
3. **Rotura** (`numerical`). Vev con las D de los 56, 58 y 94 generadores nulas (peor valor 9e-15 de |T|), signo de Fayet-Iliopoulos
   incluido, Tr Y = 0. La derivada de las D sobre los singletes tiene rango máximo (23, 25, 31), así que por la función implícita hay una
   solución exacta al lado. Álgebra sin romper: dimensión 12 en los tres. El menor valor singular no nulo es 1.1e-4, 3.4e-3 y 1.8e-2
   del mayor, frente a 1e-16 en los nulos. Los vevs están en `data/det192_check_vevs.json`.
4. **Extras.** El propio mecanismo de Higgs da masa a lo de la tabla: cada generador roto se come un multiplete de su misma
   representación. El resto necesita superpotencial; no se ha mirado.

## Límites

- Los datos de entrada (red, V, raíces de color y débil, F) vienen de `local-index-audit` 8bfad6bb. No he buscado otras inmersiones
  ni he repetido el recorrido de las 21 redes: esto prueba que existen modelos, no cuántos hay.
- LLL y la matriz de la clase C3C6C6 de W(E6) son funciones comunes del repositorio.
- No se han mirado F = 0, Yukawas, masas de los extras, fuerzas ni protón. El tamaño de los vevs está normalizado con κ = 1.
- Memoria máxima 115 MB; 12 s por modelo.

## Qué cambia en el registro

R6187 y R6452 siguen siendo ciertos con sus supuestos (cargas y raíces dentro del rango 14; R6187 ya avisa de que en det 192 la ausencia es
más débil). Lo que cae es leerlos como «Z6-I no tiene tres familias con N = 1». Conviene añadir ese enlace en ambos.

Propuestas (`numerical`):
- R6680: Independent check: the Z6-I models 26:1055, 26:1059 and 25:203 on det-192 lattices are modular invariant, N = 1, free of
  tachyons and anomalies, with exactly three net families at levels (2, 2, 10/3) and integral charges at every mass level.
- R6681: In these three models D-flat singlet vevs, Fayet-Iliopoulos term included, leave exactly SU(3) x SU(2) x U(1)_Y.
- R6682: The breaking of the level-1 product to its diagonal always eats one colour octet and one weak triplet; extras after it in the
  three models (table above).

**Siguiente paso:** usar los contenidos de después de la rotura en la prueba de fuerzas (26:1055 no tiene triplete débil), y mirar la matriz de
masas cúbica de los quarks arriba.

## Criterio de aceptación (escrito y subido antes de calcular)

Se comprueba 26:1055 y, si aguanta, 26:1059 y 25:203. De la rama `local-index-audit` se toman solo los datos del modelo: la red
izquierda L' (rango 22, det 3), el desplazamiento V, el giro derecho Z6-I y la inmersión propuesta (raíces de color y débil, y
el vector F de la carga eléctrica). Todo lo demás sale de código propio.

1. **Espectro.** Las funciones Z[k,n] se obtienen de Z[0,n] con S y T, clase a clase de L'*/L'. Vale si dos caminos distintos dan los
   mismos coeficientes (invariancia modular), 6V está en L', las degeneraciones son enteras no negativas, hay un gravitino por
   helicidad, ningún estado con masa al cuadrado negativa, y el tensor cúbico completo de anomalías (22 x 22 x 22) es el de Green-Schwarz.
2. **Inmersión.** Vale si cada raíz de cada mitad conserva Y por separado, los niveles son (2, 2, 10/3), el contenido neto es
   3 (Q, u, d, L, e) y nada más, y F está en L' con F.V entero (carga entera en todos los niveles de masa y sectores).
3. **Rotura.** Vale si hay un vev explícito de campos invariantes bajo SU(3) x SU(2) x U(1)_Y con las D de TODOS los generadores nulas,
   con el término de Fayet-Iliopoulos y su signo, y con álgebra sin romper de dimensión 12. La existencia exacta se apoya en que la
   derivada de las D tenga rango máximo en ese punto (teorema de la función implícita), no solo en un residuo pequeño.
4. **Extras.** Se cuentan antes de la rotura y después de quitar los multipletes que se comen los generadores rotos.

Cada punto se declara: aguanta, se rompe o no decidido. No se miran F = 0, Yukawas ni fuerzas.
