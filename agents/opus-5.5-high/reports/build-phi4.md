**Qué se ha construido:** el término de cuarto orden de la cuerda 9:0 a un lazo, sumando estado a estado, y la masa exacta a nivel árbol que los campos encendidos dan a los 128 escalares de la división, con el término cruzado.
**Qué predicción cambia:** *los seis campos de N30 se encienden solos y el cuarto orden los empuja más, no los frena* (B = +3,3). Pero al crecer arrastran a un doblete (1,2,1;8), que lleva fuerza débil: su masa al cuadrado se hace negativa con φ = 0,24 M_s, antes del freno (0,55). **El punto que la cuerda elige sola rompe la fuerza débil a la energía de la cuerda.** El campo 99 se cura; el color no, por otro campo.
**Qué es nuevo y qué es comprobación:** nuevo, B, la matriz completa de los ochos y los puntos con los ochos positivos. Comprobación: los 42 escalares con carga que he mirado repiten el potencial conocido a cuatro decimales; la dirección de seis campos la encontró también build-hold, por separado.

# build-phi4: ¿elige 9:0 su propio tamaño?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18335 a R18349, solo propuestas. Un autor, sin lector. *La sección A se subió antes de calcular (a35e73d9) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. La pregunta.** En 9:0 ponemos a mano el tamaño de los campos encendidos. ¿Puede salir solo? Hay que mirar cómo cambia la energía al encenderlos.

**Paso 2. La energía en tres potencias.** Sea t la suma de φ² de los campos encendidos, en unidades de la cuerda.

    orden 2:   μ · t              la masa media de un lazo
    orden 4:   B · t² · log(t)    los estados sin masa que pasan a pesar
    orden 6 y más:                productos de muchos campos

Con t pequeño, el logaritmo es negativo. *B positivo empuja hacia fuera; B negativo frena.*

**Paso 3. Cómo se cuenta B.** Cada bosón que gana masa suma; cada fermión resta.

    B = (suma de k² de los bosones) − (suma de k² de los fermiones),     masa² = g² · k · t

En una cuerda con supercompañeras las dos sumas son iguales y B = 0. En 9:0 sobreviven unos bosones y otros fermiones. *Por eso B no es cero.*

**Paso 4. Lo que sale en los seis campos que se encienden solos.** Son 46, 52, 595, 610, 673 y 679.

| | bosones corrientes | fermiones | escalares de la división | B |
|---|---:|---:|---:|---:|
| suma de k² | 5,47 | 4,78 | 2,64 | **+3,3** |

B es positivo: *el cuarto orden no frena, empuja.* El freno sigue siendo el producto de seis campos de build-hold. El tamaño sube de 0,55 a entre 0,58 y 0,74 veces M_s.

**Paso 5. El problema.** 9:0 tiene 128 escalares que nacen en el sector de la división. Son dobletes de la fuerza débil y llevan también la fuerza oculta. Su masa al cuadrado tiene dos partes:

    masa² ÷ g² = 0,088 (un lazo)  +  k · t (nivel árbol)

Hay cuatro clases, con cuatro valores de k. En los seis campos salen +0,09, +0,07, −0,09 y **−0,25**. El último gana al lazo cuando

    t = 0,088 ÷ 0,25 = 0,36   →   cada φ = 0,24 M_s

*El freno está en 0,55. Antes de llegar, ese doblete se enciende y rompe la fuerza débil*, a 10¹⁷ GeV y no a 246 GeV. Para evitarlo, el freno tendría que ser unas 25 veces más fuerte de lo natural.

**Paso 6. ¿Hay puntos sanos?** Sí, pero no son los que la cuerda prefiere. D = 0 y F = 0 dejan libres 17 números. He buscado dentro:

| Punto | k menor de los ochos | masa media de un lazo |
|---|---:|---:|
| N30, valores parecidos | −0,067 | +0,017 |
| N30, el mejor para los ochos | **+0,011** | +0,026 |
| N30, el más barato | −0,24 | **−0,0035** |
| 35 campos, valores parecidos | −0,057 | +0,022 |
| 35 campos, el mejor para los ochos | **+0,017** | +0,025 |

*Lo que salva la fuerza débil cuesta energía; lo que baja la energía la rompe.*

**Paso 7. El color y el campo 99.** La masa de 99 pasa de −0,019 a positiva: +0,006 con los 30 campos y +0,037 con solo los seis. *99 queda curado.* Pero los mismos campos empujan al 446, un (6,1,1) con color, de +0,003 a −0,027 y −0,028. En N30 también cae el 617. En cuatro búsquedas dentro de N30, el mejor punto deja todavía un color con −0,014.

**Paso 8. Qué decisión permite tomar.** *No seguir los seis campos hacia abajo como si fueran nuestro vacío* sin encender a la vez el doblete de la división. La condición nueva para cualquier punto de 9:0 es una sola matriz de 4 × 4, y cuesta un minuto. Lo que hay que buscar es un freno que actúe antes de φ = 0,24 M_s, o una cuerda cuyos escalares de la división no lleven fuerza débil.

## 1. Correcciones a la sección A

- **A1 contaba los estados que ganan masa y no decía cuáles.** Faltaban los 128 escalares de la división. En los seis campos ponen cuatro quintas partes de B. build-sister los encontró antes.
- **A1 y A3 usaban μ = +0,0012 como la mejor dirección.** Falso: miraba solo dentro de los 35 campos. En N30 hay una con −0,0035 en la tabla, −0,0030 con la malla de z más fina y −0,0031 con la cola en 3,5; extrapolando, −0,0025 ± 0,001. build-hold da −0,0023 ± 0,0006. Y con todos los neutros sueltos está la de build-pot20, −0,040 (595, 644, 679 y 687).
- **A4, el veredicto.** B no llega a 10 en ningún sitio: la salvación escrita no se cumple. La muerte tampoco se cumple entera: pedía B negativo, o mínimo solo con t mayor que 1, y en la dirección antigua el mínimo cae en t de 0,5 a 6,6 según c. *Lo que decide no estaba en la lista: los ochos.*
- **A3, la cuenta de t con B positivo** es correcta, pero olvida que cada estado trae su propio log k. Con ellos c baja en 0,4 a 1,4.

## 2. El cuarto orden (`heuristic` la fórmula, `numerical` los números; órdenes `beta`, `shape`, `stop`)

**¿Es exacto?** No. En la dirección antigua las etiquetas derechas de los campos son distintas, (2,2,2) y (1,1,4): no es un empujón de la red, y V(t) no sale entera. Uso las masas de los estados ligeros.

**Cómo.** Los escalares y fuerzas de 9:0, y sus fermiones corrientes, son las dos mitades de *una* cuerda con supercompañeras: 628 campos y 180 raíces. Monto su matriz de masas de fermiones, con los signos de la red. La mitad par da los bosones; la impar, los fermiones.

**Controles.**

| Control | Resultado |
|---|---|
| V del punto en la cuerda con supercompañeras | 10⁻³⁰, cero |
| mezcla entre las dos mitades | 0 exacto |
| suma de k² de bosones, por el potencial y por la matriz | iguales a cuatro decimales en los nueve puntos |
| fermiones de la división con un campo encendido | 0 productos: no pesan a este orden |

**Resultado.**

| Dirección | B sin los ochos | con los ochos | S ÷ B | μ |
|---|---:|---:|---:|---:|
| **seis de N30** | 0,69 | **3,3** | −1,3 | −0,0023 |
| seis antiguos | 3,89 | 4,6 | −0,4 | +0,0012 |
| 35, valores parecidos | 2,81 | 3,1 | −1,2 | +0,022 |
| 35, ochos positivos | 3,03 | 3,2 | −1,1 | +0,025 |
| N30, valores parecidos | 2,08 | 2,3 | | +0,017 |
| N30, ochos positivos | 3,01 | 3,1 | | +0,026 |
| 595, 644, 679, 687 | −0,19 | 11 | | −0,040 |

S es la suma de k² log k. La cuenta es V ÷ g² = μ t + g² t² ÷ (64π²) · [B log(g² t) + S + B c]. El número c, de los estados pesados, no está calculado: 0,22 si cuentan como un corte en τ₂ = 1. Doy c de −1 a 1.

- **Los 35 campos:** ningún mínimo fuera de cero, para ningún c. *Un lazo no los enciende.*
- **Seis antiguos:** hay un mínimo por debajo de cero en casi todos los casos, con x medio de 0,3 a 0,95. Pero sus ochos menores tienen k = −0,076 y caen en t = 1,16, antes del mínimo si c es 0,22 o menos.
- **Seis de N30, con el freno de build-hold** (λ es el tamaño del producto de seis; φ en M_s):

| λ | sin cuarto orden | c = −1 | c = 0 | c = 0,22 | c = 1 |
|---:|---:|---:|---:|---:|---:|
| 0,1 | 0,99 | 1,30 | 1,00 | 0,92 | 0,68 |
| **1** | **0,55** | 0,74 | 0,67 | 0,66 | 0,58 |
| 10 | 0,31 | 0,39 | 0,37 | 0,36 | 0,35 |

**El freno se mueve poco: de 0,55 a 0,58 a 0,74.** El signo manda hacia fuera. En todos los casos queda por encima de 0,24, donde caen los ochos.

## 3. Los ochos: matriz completa (`numerical`, fórmula exacta a nivel árbol; orden `cross`)

Choque de cuatro escalares a momento cero, con los 80 términos de la supercorriente, sus fases y los signos de la red. Incluye los términos entre campos distintos. Cada clase de carga tiene cuatro campos complejos (264, 280, 296 y 312), y la matriz es 4 × 4.

**Control, el que vale.** El mismo choque para 42 escalares corrientes con carga ((1,2,2), (6,1,1), (4,2,1) y (4̄,2,1), de las dos manos) da el término D y el término F del potencial, con los fuera de la diagonal: diferencia menor que 0,00005. La matriz sale hermítica a 10⁻⁴², y no depende de cómo se acerca el momento a cero (6 · 10⁻⁵).

| Punto, suma de φ² = 1 | k de las cuatro clases | se rompe en t |
|---|---|---:|
| **seis de N30** | −0,246; −0,087; 0,072; 0,095 | **0,36** |
| N30, valores parecidos | −0,067; −0,034; 0,010; 0,013 | 1,3 |
| N30, ochos positivos | 0,011; 0,011; 0,011; 0,050 | nunca |
| 35, valores parecidos | −0,057; −0,001; 0,032; 0,074 | 1,55 |
| 35, ochos positivos | 0,017; 0,017; 0,042; 0,050 | nunca |
| seis antiguos | −0,076; −0,076; 0,076; 0,076 | 1,16 |
| 595, 644, 679, 687 | −0,52; −0,23; 0,09; 0,16 | 0,17 |

- El término cruzado importa: en los 35, la media de la pareja es −0,029 y el valor propio es −0,057.
- «Nunca» quiere decir a este orden. Con x = 0,8 para los 30 campos, t es 24 y *las masas de los estados ligeros ya son como la de la cuerda*: fuera de la fórmula.
- **Busqué un punto con los ochos sin negativos y pendiente negativa a la vez.** En cuatro búsquedas dentro de N30, lo menos que sale es +0,022. Búsqueda local: no es una prueba.

## 4. El color con los campos encendidos (`numerical`; órdenes `coloured`, `colour`)

Masa = un lazo en el punto vacío + el ajuste de D y F que causan los empujones de un lazo. *El ajuste no depende de t.* En g² M_s²:

| Campo | vacío | N30, valores parecidos | N30, ochos positivos | solo los seis |
|---|---:|---:|---:|---:|
| **99 (4,2,1)** | −0,019 | **+0,006** | +0,012 | **+0,037** |
| 617 (4,2,1) | +0,034 | **−0,025** | −0,031 | +0,001 |
| 544, 573 (4,2,1) | +0,014 | −0,004 | −0,025 | +0,005 |
| 669 (4̄,2,1) | −0,020 | −0,005 | −0,011 | −0,012 |
| **446 (6,1,1)** | +0,003 | **−0,027** | −0,018 | **−0,028** |
| 694 (6,1,1) | −0,006 | +0,048 | +0,068 | +0,051 |

- **Quién no tiene pareja en N30** (productos de hasta cuatro campos): 99, 544, 573, 617, 669 y 446. Los otros seis (6,1,1) se juntan, y 477 con 471 a cuarto orden.
- **Una suma que no se puede mover.** Las cargas de 99, 446 y 477 suman cero fuera de nuestras fuerzas, y sus masas suman −0,018. *Ningún término D los cura a los tres.* En N30 se salva porque 477 pesa con cuatro campos. Con solo los seis encendidos no pesa, y el color se rompe seguro a este orden. `symbolic` la suma, `numerical` las masas
- **Con cualquier D sí se podría** proteger a los seis sin pareja. Con los D que N30 produce no lo he encontrado: el mejor de cuatro arranques, alargado, deja 446 en −0,012 y 617 en −0,014.

## 5. El punto de 35 campos, antes de que cayera

Con los valores de verdad y t = 1: x de 0,10 a 0,27, **fallo 0,11**, M_R = 10¹³ GeV, un top (0,82 a 0,93), quarks nuevos desde 2 · 10⁴ GeV. `numerical` D = F = 0 deja 17 direcciones complejas, no un punto. build-nine lo descarta por su neutrino. Los valores con los ochos positivos están en `data/build_phi4_point.json`, clave `positive`, y los de N30 en la clave `N30`.

## 6. Límites

- **La fórmula de B vale con g² k t pequeño.** En los seis campos, en el freno, la masa mayor es g√(0,65 · 1,8) = 0,66 M_s: en el borde.
- El ajuste de D deja fuera la parte del empujón que va por direcciones planas: ahí el punto no está quieto.
- El 0,088 de los ochos es el de build-loop20, en el punto vacío. Su cambio con t no está calculado. Haría falta que creciera siete veces para llegar al freno.
- No he bajado hasta el fondo con el doblete encendido: no sé cuánto vale.
- *No hecho:* los productos de cuatro campos sobre los 35. El punto cayó antes.
- Elegido: la cuerda, los campos de N30, g² = 0,37, λ de orden uno. Calculado: B, k y las masas.
- Frase de la lista de 32 que rompe: la supersimetría en el espacio-tiempo. Ninguna prueba general ni Lean.

## 7. Títulos propuestos

- **R18335** (`numerical`): los ceros de D y F del punto de 35 campos de 9:0 forman 17 direcciones complejas; con valores reales las fuerzas cierran con fallo 0,11.
- **R18336** (`heuristic`): el cuarto orden de un lazo en los seis campos de N30 tiene B = +3,3 y mueve el freno de 0,55 a entre 0,58 y 0,74 M_s.
- **R18337** (`numerical`): matriz de masas a nivel árbol de los escalares (1,2,1;8) de 9:0, con términos cruzados; control exacto en los escalares corrientes.
- **R18338** (`numerical`): en los seis campos de N30 un (1,2,1;8) tiene k = −0,25 y se vuelve inestable con φ = 0,24 M_s, antes del freno.
- **R18339** (`numerical`): N30 y el punto de 35 campos tienen ceros de D y F con todos los ochos positivos, y todos los hallados cuestan energía de un lazo.
- **R18340** (`numerical`): con los campos de N30 encendidos, 99 pasa a +0,006 y 446 a −0,027.
- **R18341** (`symbolic`): ningún término D hace positivas a la vez las masas de 99, 446 y 477.

**Líneas para el mapa.** 9:0, los seis campos de N30 · en peligro · se encienden solos y arrastran un doblete débil antes de frenar. 9:0, N30 · campo 99 curado · queda el 446, con color. 9:0, cuarto orden de un lazo · hecho · empuja hacia fuera, no fija x.

## 8. Siguiente paso exacto

Seguir los seis campos hacia abajo **con los cuatro dobletes 264, 280, 296 y 312 encendidos a la vez**. Hace falta su término de cuarto orden, que sale del mismo choque de cuatro escalares. Si el doblete se para en un valor del tamaño de la cuerda, 9:0 no es nuestra fuerza débil. Antes, en una línea: mirar si algún producto de tres, cuatro o cinco campos con *un* campo de fuera de N30 frena a los seis por debajo de 0,24 M_s.

---

## A. A mano, antes del cálculo

Unidades: M_s = 1, t = suma de |φ|² en una dirección con D = F = 0.

### A1. Qué contiene el término

En una dirección plana los términos D y F son cero. Queda un lazo:

    V(t) = g² μ t + (g⁴ ÷ 64π²) · B · t² · [ln(g² t) + c]

1. **μ** es la masa media ya calculada: +0,0012 ± 0,0005 en la mejor dirección.
2. **B** viene de los estados *sin masa* que ganan masa con φ. Si su masa al cuadrado es g² k t, cada bosón suma k² y cada fermión lo resta:

       B = Σ bosones k² − Σ fermiones k²

3. **c** viene de los estados pesados de la cuerda. Es un número del orden de uno, y la integral completa lo daría. *Aquí solo se estima.*

El logaritmo es obligado: los estados ligeros cortan la integral en su masa. `symbolic`

### A2. El signo

- Con t menor que 1 el logaritmo es negativo. **B positivo baja la energía; B negativo la sube.**
- En la cuerda madre, con supercompañeras, cada masa se repite en bosones y fermiones, y B = 0. *Es el control: tiene que salir cero estado a estado.*
- En 9:0 los bosones y los fermiones que quedan son conjuntos distintos. No conozco ninguna regla de suma que fije el signo de B. Sí hay una para la suma de k: es el coeficiente de una divergencia que la invariancia modular no deja aparecer, pero la compensa la torre pesada, no los ligeros.
- Lo que sé contar: las masas de los bosones salen de V; las de los fermiones, de los mismos choques de tamaño g.

### A3. Los números

g² = 0,37. Igualo los dos términos:

    g² μ t = (g⁴ ÷ 64π²) |B| t² |ln|   →   t |ln| = 64π² μ ÷ (g² |B|) = 2,0 ÷ |B|   para μ = 0,0012

- Con B del orden de 1, t sale mayor que 1: fuera de la fórmula. *No salva.*
- Con B de 20 o más, t queda en 0,03 a 0,1: **dentro de la fórmula.**

**Si B es positivo**, V sube, llega a un máximo y luego baja. El punto φ = 0 es estable y hay una barrera; pasada la barrera los campos corren hasta t del orden de exp(−c)/g², donde el corchete cambia de signo. *Ahí x saldría solo, pero de tamaño de la cuerda*, y c decide.
**Si B es negativo** y μ positivo, V sube siempre: los campos se quedan apagados. Solo con μ negativo habría un mínimo: t |ln| = 2 ÷ |B| aproximadamente.

### A4. Qué salva y qué mata

- *Salva:* B positivo y mayor que unos 10, con un mínimo en t menor que 1 para cualquier c entre −1 y 1.
- *Mata la idea de que un lazo elige x:* B negativo, o un mínimo que solo existe con t mayor que 1.
- En los dos casos g entra: el mínimo está donde g² t es fijo, luego φ² va como 1/g². *No es independiente del dilatón*, al revés que los valores de build-pot20.

### A5. ¿Hay un camino exacto?

Si la dirección fuera un solo choque "corriente de la izquierda × corriente de la derecha", sería un empujón de la red y V(t) saldría entera. En nuestra dirección hay cuatro cargas distintas, p₁ + p₂ + p₃ + p₄ = 0. *Solo valdría si todas llevaran la misma etiqueta derecha.* Se mira antes de nada.
