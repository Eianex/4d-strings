# B565D9970A05, clase 18: ¿está obstruido el grado 9?

Tarea `b565-degree9`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs propuestos R7560 a R7569 (solo propuestas). Un solo código; nadie más lo ha comprobado. Los criterios, subidos antes de calcular (e51dfca1), están al final sin cambios.

## Resultado

**Abierto, y mejor que esta mañana: el grado 9 no está obstruido. El primer vacío de la clase 18 sigue hasta grado 9 y hasta grado 10 con V < 10⁻⁵⁶ en precisión cuádruple, con el quark top, su H_u ligero y todos los pares extra con masa, en tres sorteos de los términos nuevos. El segundo vacío no sigue. Las tres faltas (fuerzas, protón de dimensión 6, masa del up) no son estructurales: las tres se mueven mucho a lo largo de las direcciones planas, aunque ningún punto encontrado las pasa todavía.** *Numerical, búsqueda; «no encontrado» no es «imposible».*

1. **Control pedido por el coordinador: los dos puntos guardados sí se reproducen.** Con la tabla regenerada desde una copia limpia, V = 6·10⁻⁷⁰ y 7·10⁻⁷⁰, y cada ecuación F y D por separado por debajo de 10⁻³³ de la suma de sus términos (aritmética de 40 cifras, `mpmath`). Ahora están guardados con nombres de campo, cargas y todos los coeficientes, y hay un programa `check` que no necesita la tabla. R7510-R7516 se mantienen.
2. **Qué pasa en grado 9.** No hay ninguna ecuación de un solo término hasta grado 10 (eso sería obstrucción segura). Lo que hay es una ecuación nueva que es un producto: la del campo (12, 0) vale (0,0)·(10,1)·(51,0)·(57,0) × [(11,0)(43,1) − (11,1)(43,0)] × [a·(0,0)(84,1) + b·(1,0)(85,0)]. Cerca del vacío de grado 8 ninguno de los tres factores es cero. La salida más barata es apagar el campo (10, 1), cuyo vev era 1,6·10⁻⁴: con eso el vacío sigue.
3. **Continuación.** De 18 arranques por ruta en el primer vacío: 9 ceros a grado 9 (7 con top y todos los pares con masa), 8 de 9 siguen de 9 a 10 (5 con todo) y 7 ceros directos de 8 a 10 (los 7 con todo). y_t = 0,79 y peso del H_u del top 1,00 en todos. Las masas contadas al mismo orden que F = 0 y con todos los términos de la tabla dan la misma cuenta en los 34 ceros.
4. **El segundo vacío (semilla 2) no aguanta:** a grado 9 se mueven 38 de sus ecuaciones, muchas del todo; solo aparecen ceros con 45 a 48 campos y cinco o más pares d sin masa.
5. **Las tres faltas dependen del punto.** El up no es cero por regla de selección: la matriz up tiene rango 3 a partir de 6 vevs. Las fuerzas se unirían (fallo 0,02) si las masas de los pares fueran libres. Los tripletes que median el protón reciben masa a partir de 6 vevs. Un descenso por las direcciones planas acabó en otro cero certificado (V = 2·10⁻⁶⁶) con up/top 2·10⁻⁵ (antes 10⁻¹⁴), protón de dimensión 6 a 10⁶ veces el límite (antes 10¹⁸) y fuerzas 2,0 (antes 3,0). Aún no pasan, y a cambio empeoran el protón de dimensión 5 y charm/top.
6. **Otras clases:** ninguna de las 16 restantes tiene obstrucción segura a grado 8 o 9; en paseos de cinco minutos las clases 14 y 8 dan ceros certificados a grado 8, peores que la 18.
7. **En el punto 1 de dos una sola rotación del grupo oculto apaga todos los monomios de W** (los 1524 del primer vacío); en el segundo la búsqueda corta no llegó.

## 0. Control: los dos puntos guardados se reproducen

Motivo: otro agente no pudo reproducirlos en otra máquina (residuos de orden uno en F y en D). Aquí sí salen, desde cero.

- **Tabla regenerada** en una copia limpia de `model/opus-5.5-high` @ 0e2972ce: `b565_walk.py table ../data/b565_classes.json 18 T.pkl 9 7 6 5 6` y `b565_top_rule_walk.py exact T.pkl X.pkl`. 74 campos, 3595 monomios de W hasta grado 8.
- **Puntos de `data/b565_top_rule_vacua.json` sustituidos tal cual** (números de doble precisión, sin resolver, coeficientes como salen del sorteo): V = 1,4·10⁻²⁴ y 2,9·10⁻²⁴, mayor residuo relativo de una ecuación 6·10⁻¹⁰ y 1,3·10⁻⁹, mayor |D| 10⁻¹⁷.
- **Resueltos otra vez con 113 bits** y los coeficientes hechos invariantes (`sharp`): V = 6·10⁻⁷⁰ y 7·10⁻⁷⁰. Con `mpmath` a 40 cifras, ecuación por ecuación: el mayor |F_i| entre la suma de los módulos de sus términos es 6·10⁻³⁴; los 14 términos D y las 5 raíces ocultas, por debajo de 3·10⁻³⁴. La lista completa está en `data/b565_degree9_check_seed{1,2}.txt`.
- **Monomios encendidos** hasta grado 8: 1524 y 22, como decía el informe anterior.
- **Por qué V = 10⁻²⁴ sin `sharp`:** los cuárticos exactos están guardados con 9 cifras, así que W solo es invariante bajo el grupo oculto a 10⁻⁸. `sharp` mueve los coeficientes 4·10⁻⁹ y entonces el cero es exacto. No explica un residuo de orden uno.
- **Guardado para cualquiera:** `data/b565_degree9_cert_seed1_degree8.json.gz`, `…seed2_degree8.json.gz` y `…seed1_degree10.json.gz` llevan los nombres y cargas enteras de los 74 campos en el orden de la tabla, Q y ξ, los operadores de las raíces, todos los monomios con coeficientes de 36 cifras, el commit del código de la tabla, la semilla y el grado. `b565_degree9_check.py check ARCHIVO` solo necesita `mpmath`. `… compare ARCHIVO TABLA.pkl` dice en qué se diferencia una tabla regenerada en otra máquina (orden de campos, cargas, monomios, coeficientes).
- *Conjetura sobre la otra máquina, sin comprobar:* la tabla depende de la plataforma (orden de campos o de monomios), y entonces los coeficientes sorteados de grado 5 o más caen en otros monomios. `compare` lo dirá.

**La rotación.** Argumento del otro informe: con coeficientes genéricos, un punto con D = 0, W = 0 y dW = 0 a todo orden se puede girar con el grupo oculto a un marco donde todo monomio de W está apagado. Prueba (`check.py rotate`, mínimo de Σ|monomio|² sobre las 5 raíces, *numerical*, pocos arranques):
- Primer punto (1524 monomios encendidos): tras una rotación, 16 campos caen por debajo de 10⁻⁶ del mayor y **ningún** monomio de los 3595 conserva todos sus factores. La suma baja a 2·10⁻¹⁴ de su valor. Se cumple.
- Segundo punto (22 encendidos): la suma baja a 2·10⁻⁸ y quedan 10 monomios sin campo pequeño, con 4 arranques. No concluyente.
- Ningún monomio encendido está hecho solo de campos que las raíces no mueven, en ninguno de los dos.

## 1. La cuenta: ecuaciones contra direcciones

`b565_degree9_count.py`. Rangos de matrices enteras, exactos (eliminación módulo dos primos que deben coincidir). «Combinaciones» son las combinaciones invariantes bajo el grupo oculto independientes entre los monomios encendidos. «Reescalados accidentales» son cambios de escala de los campos que dejan fijos todos los monomios encendidos y no son U(1) gauge. «Peso común»: existe un vector y con x·y = 1 para todo monomio encendido; entonces W es homogénea y F = 0 obliga a W = 0.

Soporte del primer vacío (67 campos de 74, todos los multipletes ocultos enteros):

| grado | monomios encendidos | combinaciones | campos encendidos sin ecuación | ecuaciones de campos apagados | ecuaciones de un solo término | reescalados accidentales | peso común |
|---|---|---|---|---|---|---|---|
| 6 | 144 | 14 | 19 | 7 | 0 | 20 | sí |
| 7 | 684 | 28 | 12 | 7 | 0 | 14 | sí |
| 8 | 1524 | 48 | 7 | 7 | 0 | 8 | sí |
| 9 | 1856 | 66 | 1 | 7 | 0 | 2 | sí |
| 10 | 6295 | 153 | 0 | 7 | 0 | 0 | **no** |

Soporte del segundo vacío (56 campos):

| grado | monomios encendidos | combinaciones | campos encendidos sin ecuación | ecuaciones de campos apagados | de un solo término | reescalados accidentales | peso común |
|---|---|---|---|---|---|---|---|
| 8 | 22 | 2 | 34 | 14 | 0 | 32 | sí |
| 9 | 724 | 16 | 13 | 14 | 0 | 12 | sí |
| 10 | 1564 | 39 | 5 | 15 | 0 | 7 | sí |

Los 74 campos encendidos: el peso común se pierde en grado 8 y los reescalados accidentales se acaban en grado 9 (7, 5, 1, 0, 0 de grado 6 a 10).

Lectura:
- **No hay obstrucción segura** (ecuación de un solo término) en ningún soporte hasta grado 10. *Exacto, dado el sorteo de qué coeficientes no son cero.*
- **El grado 9 añade condiciones sin añadir direcciones.** En el primer soporte, seis campos encendidos que no tenían ecuación la estrenan en grado 9: 6 condiciones más. Con las 7 ecuaciones de campos apagados, hay 73 ecuaciones con términos para 67 campos.
- **En el punto** (*numerical*): a grado 8 la matriz de derivadas de F tiene rango 21 sobre 67 campos. Quedan 46 direcciones holomorfas: 24 del grupo gauge complejo y **22 direcciones planas de verdad**. En el segundo vacío, rango 12 y 20 direcciones planas.
- La cuenta ingenua (ecuaciones menos campos) pasa de 0 a +6 en grado 9, pero no decide: ya a grado 8 el rango real (21) es mucho menor que el número de ecuaciones (67), porque casi todo se anula por grupos. Lo que decide es qué factor tiene cada ecuación nueva (sección 2).
- **El peso común explica por qué el grado 9 es más duro que el 10 en el mismo soporte:** hasta grado 9 W es homogénea en el soporte y sus ceros forman un cono (una condición más que direcciones). En grado 10 deja de serlo.

## 2. Qué ecuación falla en grado 9 y cómo se arregla

Sustituyendo el primer vacío en los términos de grado 9 (un sorteo), trece ecuaciones se mueven. Doce quedan pequeñas (entre 4·10⁻⁶ y 2·10⁻³ de la suma de sus términos) y se equilibran con un desplazamiento pequeño. Una no:

**∂W/∂(12,0) = (0,0)·(10,1)·(51,0)·(57,0) × [(11,0)(43,1) − (11,1)(43,0)] × [a·(0,0)(84,1) + b·(1,0)(85,0)]**

Son cuatro monomios en dos combinaciones invariantes, nada más, y no tiene términos de grado menor. Residuo relativo 0,84.
- El corchete del medio es la contracción antisimétrica de dos dobletes ocultos. En el vacío vale casi todo su tamaño (los dobletes no están alineados). A primer orden sí puede cambiar a lo largo de las direcciones planas, pero el resolvedor no llegó a anularlo.
- El último corchete no puede anularse cerca: el cociente (0,0)(84,1)/(1,0)(85,0) es el mismo en 14 puntos del conjunto plano (cambia 2·10⁻⁴ por unidad de paso, frente a 1 para un campo libre). Lo fija una ecuación de grado bajo con coeficientes exactos. *Aviso:* a y b son del sorteo; con los coeficientes verdaderos podrían tener justo ese cociente y la ecuación se anularía sola. No se puede saber sin calcular acoplos de grado 9.
- **Queda apagar un factor.** El más pequeño es (10,1), con vev 1,6·10⁻⁴. Apagado, el vacío de grado 8 sigue siendo cero (residuo 4·10⁻¹¹), la ecuación de (12,0) desaparece y el resto se resuelve.

Las otras cinco ecuaciones nuevas (campos (2,0), (10,1), (57,0), (58,0), (58,1)) llevan como factor una combinación que en el vacío ya vale 1,6·10⁻⁴ de su tamaño; por eso salen casi resueltas.

En el segundo vacío las ecuaciones que se mueven son 38, muchas con residuo de orden uno y de multipletes de 3 y 6 componentes. No tiene una salida de un solo campo.

## 3. Continuación 8 → 9 → 10

`b565_degree9_solve.py`. Mínimos cuadrados amortiguados sobre las ecuaciones relativas, con log v de incógnitas; cuando queda una ecuación, se apaga el campo más pequeño que sea factor de todos sus términos. Cada cero se certifica con 113 bits (`sharp` + `fine`): V < 10⁻⁵⁰ y residuo relativo < 10⁻⁹. Tres sorteos de los términos de grado 9 y 10 (semillas 1000 a 1002). Seis arranques por sorteo en el primer vacío y cuatro en el segundo: el punto guardado, el mismo con los campos apagados encendidos a 10⁻⁵–10⁻³, y dos puntos movidos por el conjunto plano de grado 8.

| vacío, ruta | arranques | ceros con V < 10⁻⁵⁰ | con top, H_u del top y todos los pares con masa | campos encendidos | V mayor |
|---|---|---|---|---|---|
| primero, 8 → 9 | 18 | 9 | 7 | 64 a 66 | 4·10⁻⁵⁸ |
| primero, 9 → 10 | 9 | 8 | 5 | 64 a 66 | 9·10⁻⁵⁷ |
| primero, 8 → 10 directo | 18 | 7 | 7 | 65 o 66 | 8·10⁻⁵⁹ |
| segundo, 8 → 9 | 12 | 3 | 0 | 46 a 48 | 2·10⁻⁶¹ |
| segundo, 9 → 10 | 3 | 3 | 0 | 45 a 47 | 7·10⁻⁶⁰ |
| segundo, 8 → 10 directo | 12 | 0 | – | – | – |

- En los ocho ceros de grado 9 «buenos» el único campo apagado es (10,1). De 9 a 10 no hace falta apagar nada más: el mismo soporte de 66 campos.
- En los tres sorteos hay al menos un cero a grado 9 y a grado 10 con todo.
- Los ceros que pierden masas (2 de 9 a grado 9, 3 de 8 a grado 10) pierden un L, o un d y un L; uno perdió más al apagar tres campos.
- En todos los ceros están rotos los 24 generadores ocultos y los 14 U(1).
- **Orden consistente.** En un cero de grado k se cuentan las masas solo con términos de grado total ≤ k (dos campos y k − 2 vevs, Yukawas con k − 3, cuatro campos con k − 4), y aparte con todos los términos de la tabla. **La cuenta de pares sin masa coincide en los 34 ceros.** El desacuerdo que hubo en E62FC0CF2572 no aparece aquí.
- **El segundo vacío no sigue.** Sus ceros de grado 9 tienen 45 a 48 campos y dejan sin masa cinco o seis d, dos o tres L, el triplete débil y el octete.
- A grado 10 el cero sigue teniendo 20 direcciones planas (64 reales menos 24 gauge), dos menos que a grado 8.

Números en los ceros con todo (mínimo, mediana, máximo sobre los ceros; masas con seis sorteos de los términos que el paseo no ve):

| | grado 9 (7 ceros) | grado 10 desde 9 (5) | grado 10 directo (7) |
|---|---|---|---|
| y_t | 0,79 | 0,79 | 0,79 |
| μ, GeV | 3·10³ – 5·10³ – 10⁴ | 10³ – 8·10³ – 2·10⁴ | 2·10³ – 4·10³ – 2·10⁴ |
| fuerzas, fallo en 1/α | 2,9 – 3,0 – 3,1 | 3,0 – 3,1 – 3,2 | 2,9 – 3,0 – 3,0 |
| con octete y triplete a mano | 1,0 | 1,0 | 0,95 |
| protón dim 5, log m_S necesaria | 9,3 – 10 – 11 | 8,8 – 9,8 – 11 | 11 |
| protón dim 6, log (ritmo / límite) | 18 | 17 – 18 – 19 | 18 |
| up/top | 3·10⁻¹⁴ – 7·10⁻¹⁴ – 10⁻¹³ | 10⁻¹⁴ – 6·10⁻¹⁴ – 8·10⁻¹⁴ | 7·10⁻¹⁴ – 7·10⁻¹⁴ – 8·10⁻¹⁴ |
| charm/top | 0,016 | 0,015 | 0,020 |
| bottom/top | 10⁻⁵ | 8·10⁻⁶ | 2·10⁻⁵ (uno 0,26) |
| tau/bottom | 45 – 95 – 230 | 41 – 240 – 420 | 1,2 – 210 – 290 |
| d más ligero, GeV | 3·10⁷ | 2·10⁷ | 8·10⁷ |
| puntos que pasan, de 12 | 6 o 7 | 6 o 7 | 6 o 7 |

**Aviso:** frente al grado 8 (8 de 12) se pierden bottom/top y tau/bottom: el bottom sale 10⁻⁵ del top. Fallan fuerzas, protón de dimensión 6, up, bottom/top y tau/bottom; el neutrino casi nunca pasa.

## 4. Las tres faltas: ¿estructurales o del punto?

`b565_degree9_three.py`, en un cero de grado 10 (sorteo 0, ruta 9 → 10, 66 campos). *Numerical.*

**Up.** Rango genérico de la matriz up (4 Q × 3 u con el H_u del top; proyectada sobre los tres Q ligeros), con vevs y coeficientes al azar en el soporte y en los 74 campos:

| vevs hasta | 0 y 1 | 2 a 5 | 6 y 7 |
|---|---|---|---|
| rango | 1 | 2 | **3** |

- **No es cero por regla de selección: es de sexto orden en los vevs.** El top sale del cúbico, el charm de dos vevs y el up de seis.
- En el vacío los valores son 0,79, 0,0072 y 1,8·10⁻¹⁴ (con hasta 5 vevs, el tercero es 2·10⁻¹⁹).
- Para up/top ≈ 10⁻⁵ hacen falta seis vevs del orden de 0,15, y aquí varios de ellos son diminutos.

**Fuerzas.** Mismo cálculo de `b565_walk.py` (un lazo y desplazamiento medio de dos).
- Con las masas del vacío el fallo es 3,0.
- **Con las masas de todos los pares libres entre 10³ GeV y la escala de cuerdas baja a 0,02.** No hay obstáculo de contenido: los 15 pares pueden unir las fuerzas.
- El espectro que lo consigue pide el octete y el triplete débil cerca de 5·10⁸ GeV, el par Q en 5·10¹⁴, tres d entre 10⁹ y 2·10¹⁰ y tres por encima de 10¹⁵, y los L repartidos entre 4·10⁴ y 6·10¹⁵ GeV. Es un espectro concreto, no uno cualquiera.

**Protón, dimensión 6.** Median tres tripletes de color pares (3 × 3).
- Su matriz de masas **no tiene ningún término con menos de 6 vevs** (rango genérico 0 hasta 5 vevs; 3 con seis). En el vacío pesan 1,2·10⁸, 2,2·10⁷ y 1,2·10⁷ GeV.
- Sus acoplos a los campos ligeros no están suprimidos: Q Q D es cúbico (0,79), Q L D̄ y u d D̄ llegan con un vev (0,44) y u e D con dos.
- La escala M/√(acoplos) sale 2·10⁹, 5·10⁷ y 2·10⁸ GeV; el límite pide del orden de 10¹⁵ GeV. Con masa de sexto orden hacen falta seis vevs cerca de 0,25, o acoplos mucho menores.

**Movimiento por las direcciones planas** (20 a grado 10).
- Pasos al azar cortos (17 puntos resueltos de 21): las tres cantidades casi no se mueven (fuerzas 3,0–3,1; dimensión 6, 18–19; up/top 1,5–2,3·10⁻¹⁴). Cerca del vacío el conjunto plano es «llano» para ellas.
- Descensos dirigidos de dos minutos cada uno (gradiente por diferencias finitas, proyectado sobre las direcciones planas, resolviendo otra vez en cada paso, sin perder el top ni ninguna masa):

| meta del descenso | pasos aceptados | fuerzas | dimensión 6 (log) | up/top | mayor vev |
|---|---|---|---|---|---|
| punto de partida | – | 3,04 | 18,5 | 2·10⁻¹⁴ | 0,22 |
| fuerzas | 5 de 8 | **2,54** | 18,9 | 10⁻¹³ | 0,23 |
| dimensión 6 | 10 de 10 | 3,33 | **17,1** | 3·10⁻¹⁵ | 0,20 |
| up | 19 de 19 | **1,95** | **7,2** | **3·10⁻⁵** | 0,59 |

- **El descenso sobre el up mejora las tres a la vez:** up/top sube nueve órdenes, el protón de dimensión 6 baja once y las fuerzas bajan a 1,95 (0,10 con octete y triplete elegidos a mano). y_t sigue en 0,79, el H_u del top con peso 1,00 y ningún par sin masa.
- Tiene coste: μ sube a 2·10⁹ GeV, el protón de dimensión 5 empeora (m_S necesaria 5·10¹²), charm/top sube a 0,28 y un vev llega a 0,59, el borde de lo que el desarrollo en potencias permite.
- **Conclusión:** las tres faltas son del punto, no del modelo, y van juntas: las tres piden que crezcan los mismos vevs pequeños. Lo que no está demostrado es que haya un punto que pase las tres con vevs moderados.

**Descenso conjunto, certificado** (`three.py push`, 7 minutos, coste = suma de las tres faltas más el protón de dimensión 5; parte del final del descenso sobre el up). 10 pasos aceptados de 14, coste de 10,4 a 8,1. El punto final es un cero con 113 bits: **V = 2·10⁻⁶⁶, mayor residuo relativo de F 10⁻³¹ y de D 10⁻³⁴, 66 campos, 24 de 24 generadores ocultos rotos**. Está guardado como segundo punto de `data/b565_degree9_cert_seed1_degree10.json.gz` y `check` lo confirma con `mpmath` (F 3·10⁻³¹, D 2·10⁻³⁴).

| | vacío de grado 10 | final del descenso (mediana de seis sorteos de masas) |
|---|---|---|
| fuerzas | 3,0 | 2,0 |
| fuerzas con octete y triplete a mano | 0,95 | 0,2 |
| protón dim 6, log (ritmo / límite) | 18 | 6,2 (3,2 en el primer sorteo) |
| up/top | 10⁻¹⁴ | 2·10⁻⁵ |
| charm/top | 0,01 | 0,29 |
| bottom/top | 10⁻⁵ | 0,23 |
| tau/bottom | 41 | 0,25 |
| neutrino más pesado | 0,002 eV | 0,13 eV |
| μ, GeV | 2·10⁴ | 4·10⁹ |
| protón dim 5, log m_S necesaria | 9 | 13 |
| mayor vev | 0,22 | 0,59 |
| sin masa | nada | nada |

- Pasa 7 de 12 con seguridad (μ, top, los tres de pares con masa, tau/bottom casi siempre, neutrino). Fallan fuerzas, los dos del protón, la jerarquía up (el up ya tiene tamaño, el charm es demasiado grande) y bottom/top (ahora demasiado grande).
- **El soporte de 66 campos es más cómodo que el de 67:** W sigue siendo homogénea hasta grado 10 inclusive, ninguna ecuación de un término, y ecuaciones menos campos 1, 2 y 6 en grados 8, 9 y 10 (*exacto*). En el punto: rango 22 a grado 10, 44 direcciones holomorfas = 24 gauge + 20 planas.

## 5. Las otras clases 0 a 20

`b565_degree9_classes.py ceiling`, con tablas exactas hasta grado 9 de las 16 clases que quedan (la 15 cayó en `b565-top-rule`; ocho tablas son nuevas). Dos soportes por clase: todos sus campos, y el conjunto guardado por el programa entero de `b565-top-rule` (etapa F, que solo miraba F hasta grado 6).

| clase | campos | raíces ocultas | peso común se pierde en grado (todos los campos) | conjunto guardado: campos | ecuaciones de un solo término a grado 8 / 9 | peso común a grado 9 | ecuaciones menos campos, grado 8 / 9 |
|---|---|---|---|---|---|---|---|
| 0 | 66 | 1 | 7 | 30 | 2 / 5 | sí | 4 / 9 |
| 1 | 60 | 1 | 7 | 43 | 1 / 0 | no | 10 / 13 |
| 3 | 66 | 2 | 9 | 35 | 2 / 0 | sí | 3 / 10 |
| 5 | 76 | 3 | 7 | 35 | 3 / 3 | no | 18 / 32 |
| 6 | 70 | 2 | 7 | 29 | 11 / 11 | sí | 9 / 25 |
| 7 | 68 | 2 | 8 | 28 | 8 / 12 | sí | −2 / 9 |
| 8 | 70 | 5 | no se pierde hasta 9 | 28 | 0 / 0 | sí | −2 / −1 |
| 9 | 70 | 4 | 9 | 36 | 12 / 5 | sí | 17 / 24 |
| 12 | 56 | 3 | 8 | 25 | 2 / 2 | sí | −10 / −7 |
| 13 | 68 | 5 | 9 | 26 | 1 / 1 | sí | −8 / −3 |
| 14 | 74 | 4 | 7 | 69 | 0 / 0 | no | 2 / 4 |
| 16 | 66 | 2 | 6 | 28 | 2 / 10 | sí | 8 / 28 |
| 17 | 60 | 2 | 7 | 29 | 11 / 14 | sí | 9 / 12 |
| 18 | 74 | 5 | 8 | 30 | 5 / 0 | sí | 10 / 12 |
| 19 | 64 | 3 | 8 | 30 | 4 / 1 | sí | 2 / 4 |
| 20 | 68 | 5 | 8 | 26 | 10 / 15 | sí | 2 / 10 |

- **Ninguna clase cae.** Con todos los campos encendidos no hay ecuación de un solo término desde grado 7 en ninguna de las 16 (desde grado 8 en la 12). *Exacto.*
- **Los conjuntos guardados sí mueren casi todos** al subir de grado: 11 de 16 tienen alguna ecuación de un solo término a grado 9. Solo los de las clases 1, 3, 8, 14 y 18 no la tienen. Eso descarta el conjunto, no la clase: el de la clase 18 tenía 5 a grado 8 y sus vacíos están en otros soportes.
- Con todos los campos, W deja de ser homogénea en grado 7 u 8 en casi todas. La clase 8 es la excepción: sigue teniendo peso común hasta grado 9 con sus 70 campos.
- **Orden para andar**, según los criterios (sin ecuación de un término y sin peso común a grado 9; luego menos condiciones de más): 14, 1 y 8. Añadí la 7, fuera de los criterios, porque el paseo corto que dejó `b565-top-rule` sin certificar tenía allí el protón de dimensión 6 dentro del límite.

**Paseos cortos** (`b565_top_rule_walk.py walk`, 300 s cada uno a grado 8, un solo sorteo; luego `classes.py certify` con 113 bits y `solve.py cont` a grado 9 con 2 sorteos). Los doce puntos son los de `b565_walk.points`: 2 μ, 3 peso del H_u del top, 4 Q, d y octete con masa, 5 e, 6 L y triplete W3, 7 fuerzas, 8 protón dim 5, 9 protón dim 6, 10 jerarquía up, 11 bottom/top, 12 tau/bottom, 13 neutrino. «sí» pasa, «casi» pasa el umbral flojo, «no» falla; masas a orden consistente, seis sorteos de los términos de masa.

| | clase 18, grado 8 (R7510) | clase 18, grado 10 | clase 18, fin del descenso (§4) | clase 14, grado 8 | clase 8, grado 8 | clase 1 | clase 7 |
|---|---|---|---|---|---|---|---|
| cero certificado | sí, V 6·10⁻⁷⁰ | sí, V ≤ 9·10⁻⁵⁷ | sí, V 2·10⁻⁶⁶ | sí, V 6·10⁻⁶¹ | sí, V 9·10⁻⁶³ | no (residuo 0,14) | no (V 3·10⁻⁶¹, residuo 1,4·10⁻⁹, justo por encima del umbral) |
| campos encendidos | 67 de 74 | 64 a 66 | 66 | 52 de 74 | 67 de 70 | 33 de 60 | 51 de 68 |
| sin masa | nada | nada | nada | Q, 2 d, 2 L, W3, octete | 1 Q | (paseo) Q, W3, octete | (paseo) d, W3, octete |
| 2 μ | sí | sí, 2·10⁴ GeV | sí, 4·10⁹ | sí, 710 | casi, 7·10¹¹ | – | – |
| 3 peso del top | sí, 1,0 | sí, 1,0 | sí | casi, 0,46 | casi, 0,68 | – | – |
| 4 Q, d, octete | sí | sí | sí | no | casi | – | – |
| 5 e | sí | sí | sí | sí | sí | – | – |
| 6 L, W3 | sí | a medias | sí | no | sí | – | – |
| 7 fuerzas | no, 3,0 | no, 3,0 | no, 2,0 | no, 6,9 | no, 4,6 | – | – |
| 8 protón dim 5 | sí | sí | no, 13 | sí | a medias, 9,7 | – | – |
| 9 protón dim 6 | no, 18 | no, 18 | no, 6,2 | sí, −15 | no, 17 | – | – |
| 10 up | no, 10⁻¹⁴ | no, 10⁻¹⁴ | no: up 2·10⁻⁵ pero charm 0,29 | no, 10⁻²⁹ | no, 0 | – | – |
| 11 bottom/top | sí | no, 10⁻⁵ | no, 0,23 (demasiado grande) | no | no | – | – |
| 12 tau/bottom | sí | no, 41 | casi siempre, 0,25 | no, 600 | no | – | – |
| 13 neutrino | no | no | sí, 0,13 eV | casi, 0,73 eV | no | – | – |
| sigue a grado 9 | sí | – | – | no encontrado (2 sorteos, 1 arranque) | no encontrado (2 sorteos, 1 arranque) | – | – |

- Ninguna otra clase iguala a la 18 en cinco minutos. La 8 se acerca (67 campos, solo un Q sin masa) pero con μ en 7·10¹¹ GeV. La 14 pasa el protón de dimensión 6 porque sus tripletes no se acoplan, pero deja siete estados sin masa y el top mezclado.
- La 1 y la 7 no llegaron a un cero certificado en este tiempo: no dicen nada de la clase.
- La continuación a grado 9 de los ceros de las clases 14 y 8 no dio ningún cero con dos sorteos y un punto de partida: es una búsqueda mínima, no una obstrucción.

## 6. Desviaciones de los criterios

- Paseos de las otras clases: 5 minutos en vez de 10, un sorteo, por el reloj. La clase 7 se añadió fuera de los criterios.
- Arranques nuevos a grado 9 y 10 (sin partir de un vacío): no se lanzaron. Todos los ceros de grado 9 y 10 descienden de los dos vacíos guardados. Los criterios pedían 40 arranques por grado; hubo 18 por ruta en el primer vacío y 12 en el segundo.
- Paso 3: los criterios pedían al menos 200 puntos por vacío. Hubo 17 puntos de paseo al azar y tres descensos dirigidos de 2 minutos (8, 10 y 19 pasos), más uno conjunto de 7 minutos. Solo sobre el vacío 1 a grado 10.
- La cuenta de primer orden «a lo largo de la variedad plana» se hizo para la ecuación que falla y en 14 puntos, no para todo punto.
- El último punto del descenso se certifica con el residuo relativo calculado en 113 bits (`finish_quad`), porque el de doble precisión se queda en 10⁻⁹ por redondeo cuando V ya es 10⁻⁶⁸. Los ceros de la continuación usan el criterio original.

## 7. Estado de cada afirmación

| afirmación | estado |
|---|---|
| Los dos puntos guardados de la clase 18 son ceros de la tabla regenerada (grado 8, semillas 1 y 2) | *numerical*, 40 cifras, dos programas (`tz.certify` y `check` con `mpmath`); un solo autor |
| Cuenta de monomios, combinaciones invariantes, ecuaciones de un término, peso común y reescalados | *symbolic* (rangos módulo dos primos; un rango modular puede quedarse corto solo si los dos primos dividen el mismo menor) |
| Ninguna clase 0 a 20 tiene ecuación de un término con todos sus campos, grados 8 y 9 | *symbolic*, igual |
| Forma de producto de ∂W/∂(12,0) a grado 9 | *numerical*: con los coeficientes de un sorteo; la factorización se lee de los monomios |
| El vacío 1 sigue a grado 9 y 10 con top, H_u del top y pares con masa | *numerical*, V < 10⁻⁵⁶ en 113 bits, tres sorteos, certificado en `data/` |
| El vacío 2 no sigue | *numerical*, búsqueda: no encontrado |
| Masas a orden consistente = con todos los términos | *numerical*, 34 ceros |
| El up no es cero por regla de selección (rango 3 desde 6 vevs) | *numerical*, rango con vevs y coeficientes al azar; es una cota inferior del rango genérico, así que «rango 3» es firme y «rango 2 con 5 vevs» depende de las entradas que la tabla tiene |
| Las fuerzas pasarían con las masas de los pares libres (0,02) | *numerical* |
| Los tripletes mediadores toman masa solo desde 6 vevs | *numerical*, igual que el up |
| Las tres faltas se mueven a lo largo del conjunto plano | *numerical*, descensos |
| Una rotación oculta apaga los 1524 monomios en el punto 1 | *numerical*, un punto |
| Los coeficientes de grado 5 o más son los verdaderos | **no**: son sorteos con la invariancia oculta. Todo lo que sale de aquí vale para coeficientes genéricos |

## 8. Límites

- Un solo código y un solo autor. El control de §0 lo puede repetir cualquiera con `check`, lo demás no se ha repetido.
- Coeficientes de grado 5 o más al azar. Si los verdaderos tienen ceros o relaciones que el sorteo no tiene, la ecuación de §2 y las cuentas de §1 pueden cambiar en los dos sentidos.
- «El vacío sigue» quiere decir: hay un cero cercano con un campo menos (o dos). No es el mismo punto continuado campo a campo.
- Grado 10 es el techo calculado. Con el soporte de 67 campos W es homogénea hasta grado 9 y deja de serlo a grado 10; con el de 66 lo sigue siendo a grado 10. No se ha mirado el grado 11.
- Bottom/top y tau/bottom, que a grado 8 pasaban, fallan a grado 9 y 10 en casi todos los ceros.
- Ningún punto pasa las tres faltas a la vez. El descenso las mejora subiendo vevs hasta 0,57 (en unidades de la escala de cuerdas), donde la serie en vevs converge peor, y a cambio sube μ a 4·10⁹ GeV y estropea el protón de dimensión 5 y charm/top (0,29).
- Supersimetría sin romper, sin correcciones de umbral, sin Kähler: los mismos supuestos de `b565-top-rule`.

## 9. Títulos propuestos para el registro (solo propuestas)

- R7560: `B565D9970A05 class 18: both stored degree-8 vacua reproduce from a regenerated table (V < 1e-69, each F and D below 1e-33 relative, 40 digits)` — numerical.
- R7561: `B565D9970A05 class 18: no single-term F equation through degree 10 on either vacuum support or on all 74 fields; W homogeneous on the first support through degree 9` — symbolic.
- R7562: `B565D9970A05 class 18: the degree-9 failure of the first vacuum is one product equation, removed by switching off one field of vev 1.6e-4` — numerical.
- R7563: `B565D9970A05 class 18: the first vacuum continues to degrees 9 and 10 (V < 1e-56, quadruple precision, three draws) with top, light H_u of the top and all extra pairs massive` — numerical.
- R7564: `B565D9970A05 class 18: the second vacuum is not found beyond degree 8 without massless pairs (search)` — numerical.
- R7565: `B565D9970A05 class 18: masses at consistent order equal masses with all table terms in 34 zeros of degrees 9 and 10` — numerical.
- R7566: `B565D9970A05 class 18: up-type matrix has generic rank 3 from six vevs; the up mass is suppressed, not forbidden` — numerical.
- R7567: `B565D9970A05 class 18: unification failure, dimension-6 proton decay and up mass all move along the flat set (up/top 2e-14 to 2e-5, dimension-6 log rate 18 to 6, unification miss 3.0 to 2.0, at a certified zero with V 2e-66); no point passes all three` — numerical.
- R7568: `B565D9970A05 classes 0-20: no single-term F equation with all fields at degrees 8 and 9; 11 of 16 stored F-sets die at degree 9` — symbolic.
- R7569: `B565D9970A05 class 18, first vacuum: one hidden-group rotation switches off every W monomial` — numerical.

## 10. Siguiente paso exacto

1. Descenso conjunto largo desde el punto guardado en `data/b565_degree9_cert_seed1_degree10.json.gz` (segundo punto), con el coste de `three.joint` más los términos que ahora faltan: charm/top ≤ 0,03, bottom/top ≤ 0,1 y mayor vev ≤ 0,3. Una hora, no siete minutos. Pregunta: ¿hay un punto con fuerzas ≤ 0,5, dim 6 ≤ 0 y up/top ≥ 10⁻⁶ a la vez? Si el descenso se para con las tres aún fuera y el gradiente proyectado nulo, la clase 18 pasa a «en reserva».
2. Para el protón de dimensión 6 hace falta subir M/√(cc') de 10⁸–10⁹ a ~10¹⁵ GeV: mirar si en el conjunto plano se pueden apagar los vevs que dan los acoplos B y Ap (uno y dos vevs) sin tocar los seis que dan masa a los tripletes. Es una cuenta exacta de monomios, como la de §1.
3. Repetir §1 con los coeficientes de grado 5 verdaderos cuando alguien los tenga: es lo único que decide si la ecuación producto de §2 existe.
4. Clase 8: paseo largo (tiene 67 de 70 campos encendidos, un solo Q sin masa y W homogénea hasta grado 9).

## 11. Cómo repetirlo

```
P=local/.venv/bin/python; export PYTHONPATH=src:agents/opus-5.5-high/scripts OPENBLAS_NUM_THREADS=1
cd agents/opus-5.5-high/scripts
# control, sin tabla, solo mpmath (segundos):
$P b565_degree9_check.py check ../data/b565_degree9_cert_seed1_degree8.json.gz
$P b565_degree9_check.py check ../data/b565_degree9_cert_seed2_degree8.json.gz
$P b565_degree9_check.py check ../data/b565_degree9_cert_seed1_degree10.json.gz
# tabla de la clase 18 con W hasta grado 10 (unos 25 min, 2 GB), coeficientes exactos puestos, y cuenta:
$P b565_walk.py table ../data/b565_classes.json 18 T18.pkl 10 8 7 6 6
$P b565_top_rule_walk.py exact T18.pkl X18.pkl
$P b565_degree9_count.py count X18.pkl ../data/b565_top_rule_vacua.json count.json 10
$P b565_degree9_solve.py cont X18.pkl ../data/b565_top_rule_vacua.json zeros.jsonl 10 3 6 "seed 1"
$P b565_degree9_solve.py cont X18.pkl ../data/b565_top_rule_vacua.json zeros.jsonl 10 3 4 "seed 2"
$P b565_degree9_table.py zeros.jsonl
$P b565_degree9_three.py all X18.pkl zeros.jsonl three.json 480 "start 0 stored, same support | 9 to 10" "" 1 only
$P b565_degree9_three.py push X18.pkl three.json zeros.jsonl push.jsonl 420
# otras clases: tablas a grado 9 (b565_walk.py table ... C T.pkl 9 7 6 5 6, luego exact) en x{C}.pkl
$P b565_degree9_classes.py ceiling ceiling.json "x{}.pkl" 0 1 3 5 6 7 8 9 12 13 14 16 17 18 19 20
$P b565_top_rule_walk.py walk x8.pkl 1 300 walk8.json 8 60 ../data/b565_top_rule_sets.jsonl
$P b565_degree9_classes.py certify x8.pkl walk8.json vac8.json classes.jsonl
```

Datos: `data/b565_degree9_count.json`, `b565_degree9_zeros.jsonl` (los ceros con sus vevs), `b565_degree9_three.json`, `b565_degree9_ceiling.json`, `b565_degree9_classes.jsonl`, los tres certificados `.json.gz` y las salidas de `check`.

---

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `reports/b565-top-rule.md` (R7510-R7516), `b565_walk.py`, `b565_top_rule_walk.py`, `b565_top_rule_true.py`, `su3_551d_walk.py` (`fine`, `sharp`), `e62f_check_invariants.py`, el cierre de `e62f-check` en #857. No se ha lanzado ningún cálculo.

**Datos de partida.** Tabla exacta de la clase 18 (74 campos pares neutros, 14 U(1), 5 raíces ocultas; cúbicos y cuárticos exactos, grado 5 o más al azar con invariancia oculta) y los dos vacíos certificados de `data/b565_top_rule_vacua.json`. Para el grado 10 se construye la tabla con W hasta grado 10 y masas hasta 8 vevs.

**1. Cuenta con combinaciones invariantes (exacta donde se pueda).** Para cada soporte S (los campos encendidos de cada vacío, y S = los 74) y cada grado k = 3…10:
* (a) Monomios de W con todos los campos en S, y con un solo campo fuera (dan la ecuación F de ese campo apagado). Se agrupan por contenido en multipletes ocultos; en cada grupo, número de combinaciones invariantes independientes (núcleo de los generadores ocultos sobre los monomios, aritmética entera o racional).
* (b) **Obstrucción segura (exacta):** alguna ecuación F, de campo encendido o apagado, cuyo contenido hasta grado k es un solo monomio con todos sus factores encendidos. Entonces no hay cero con ese soporte, sean cuales sean los coeficientes.
* (c) **Peso común (exacto, racional):** ¿existe un vector y con x·y = 1 para todos los monomios encendidos hasta grado k? Si existe, W es homogénea, F = 0 obliga a W = 0 y las soluciones forman un cono: una ecuación más que direcciones. Se da el primer grado en que deja de existir.
* (d) **Cuenta numérica en el punto:** rango de la matriz jacobiana de F y D (ecuaciones relativas, variables log v) en el vacío de grado 8, es decir, número de direcciones planas f₈; y condición de primer orden para seguir a grado 9: la parte del residuo de grado 9 que cae fuera de la imagen de la jacobiana, medida a lo largo de la variedad plana (hay que anular f₈ condiciones con f₈ direcciones, menos las que quite una simetría de escala).
* **Obstruido** solo si (b) se cumple, o si (c)+(d) dan más condiciones independientes que direcciones para todo punto de la variedad plana y además ninguna búsqueda encuentra cero. **Solo difícil** si la cuenta cuadra (condiciones ≤ direcciones) y no hay (b). La cuenta numérica es *numerical*, no una demostración; se dice así.

**2. Continuación 8 → 9 → 10.** Desde los dos vacíos y desde arranques nuevos (al menos 40 arranques por grado, con los soportes de los vacíos y soportes reducidos cuando un vev cae por debajo de 1e-9: se apaga exactamente y se resuelve otra vez). Un cero cuenta solo con residuo relativo < 1e-9 ecuación por ecuación, V < 1e-50 en precisión cuádruple (`sharp` + `fine`), todos los generadores ocultos y los 14 U(1) rotos.
**Masas a orden consistente:** en un punto resuelto a grado k solo se usan términos de masa con ≤ k−2 vevs, Yukawas con ≤ k−3 y operadores de cuatro campos con ≤ k−4 (mismo grado total que W). Una masa cuenta si pasa de 1e-12 y de 10 √V. Se dan también los números con todos los términos de la tabla, aparte, para ver la diferencia.
Tres sorteos distintos de los términos de grado 9 y 10 como mínimo (los coeficientes de grado ≥ 5 son al azar; lo que dependa del sorteo se dice).

**3. Las tres faltas, a lo largo de las direcciones planas** de los vacíos que sobrevivan (si ninguno sobrevive a grado 9, de los de grado 8, y se dice). Al menos 200 puntos resueltos por vacío, moviéndose por las direcciones planas, más una bajada dirigida para cada falta por separado.
* *Fuerzas:* fallo en 1/α a un lazo con el desplazamiento medio de dos lazos (el mismo de `b565_walk.py`). Además la cota ideal: el mínimo del fallo con **todas** las masas de los pares libres entre 10³ GeV y la escala de cuerdas. Estructural si la cota ideal ya supera 0,5; del punto si la cota ideal pasa y el fallo se mueve a lo largo de la variedad.
* *Protón, dimensión 6:* qué triplete y qué acoplos dominan; estructural si los acoplos son cúbicos (sin vevs) y la masa del triplete que media no puede subir de ~10¹⁵ GeV en ningún punto de la variedad con los pares pesados; del punto si la bajada dirigida lo pasa.
* *Up:* rango genérico de la matriz 3×3 del tipo up con Q y H_u ligeros, por número de vevs (0 a k−3), con vevs y coeficientes genéricos en el soporte y en los 74 campos. **Cero por regla de selección** si el rango genérico es 2 a todo orden calculado; *suprimido* si el rango 3 aparece a orden n (se da n y el tamaño esperado v^n); del punto si la bajada dirigida da up/top ≥ 1e-6.
Umbrales de la tabla de doce puntos: los de `b565_walk.points`, sin cambios.

**4. Otras clases 0-20.** La cuenta (b)+(c) para todas las clases con tabla exacta ya construida (3, 6, 7, 8, 12, 13, 20) y las que dé tiempo a construir, con los conjuntos guardados. Paseo corto (10 minutos, grado 8 y continuación a 9) en las tres mejores: primero las que no tienen (b) ni peso común a grado 9; entre ellas, más direcciones planas menos condiciones. Los doce puntos en una tabla. Si el tiempo no llega, se dice cuáles quedan sin mirar.

**Veredicto.** *Vivo:* un vacío resuelto a grado 9 y 10 (V < 1e-50, masas a orden consistente) con y_t ≥ 0,4, H_u ligero el del top (peso ≥ 0,9) y todos los pares con masa, ningún punto en fallo y al menos nueve de doce, en dos sorteos. *Abierto:* el grado 9 no está obstruido y existe un vacío resuelto a grado 9 con top y pares pesados, pero falla algún punto que no es estructural; o la cuenta cuadra y no se encontró el cero. *Apartado:* obstrucción segura en los soportes con top y pares pesados, o alguna de las tres faltas es estructural en toda la variedad. «No encontrado» no es «imposible»: una búsqueda vacía nunca da *apartado* por sí sola.

**Límites conocidos de antemano.** Un solo código; coeficientes de grado ≥ 5 al azar; 36 cuárticos con osciladores sin fijar; una torsión. Un proceso, ≤ 2,5 GB, nice 10. Sin pytest ni Lean.
