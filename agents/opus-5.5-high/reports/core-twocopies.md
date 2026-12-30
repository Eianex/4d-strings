**Decisión en 4D que cambia: la ley puede tener una segunda frase, del lado de las cargas, pero no con el mismo rango que la primera. El 5/3 se deduce si *toda* carga suelta es entera, también la de lo que nunca se ha podido fabricar. Eso no está observado. Se escribe como hipótesis que se puede tumbar, no como hecho.**

# core-twocopies: ¿por qué dos copias?

> **Nota del 30 de diciembre de 2026, integración 82.** Registrado como R13401 a R13412; un autor. Repetido entero, misma salida. Queda **abierta** en el mapa: «a cualquier masa» es impuesto.

## Una página para el propietario

**La segunda frase.**

> En la cuerda, el color y la fuerza débil son dos fuerzas separadas e igual de fuertes. Si **ninguna** partícula suelta, por pesada que sea, lleva una fracción de la carga del electrón, cada una de esas dos fuerzas reúne **al menos dos unidades** de fuerza básica. Con dos, la hipercarga sale en la proporción **5/3**.

**Lo débil, primero.** «No se han visto fracciones» es un hecho. «No existen a ninguna masa» no lo es.
- El LHC ha mirado hasta 640 GeV. La cuerda está cerca de 5·10¹⁷ GeV: faltan 15 ceros.
- En la materia corriente hay, como mucho, una por cada 10²² protones y neutrones, más o menos. Solo dice que quedaron pocas.
- Con una sola copia, las fracciones podrían existir y ser pesadísimas. Nadie las habría visto.

**Paso 1. La pieza que mide la carga.** Si toda carga suelta es entera, la cuerda contiene una vibración especial, que cuenta esa carga. Su energía tiene que ser un número entero. Es la suma de tres trozos: color, débil e hipercarga.

**Paso 2. Lo que aporta una copia,** con la proporción 5/3: 1/3 + 1/4 + 5/12 = **1**. Cada copia aporta exactamente 1.

| copias | color | débil | hipercarga | suma | qué es esa vibración |
|---:|---:|---:|---:|---:|---|
| 1 | 1/3 | 1/4 | 5/12 | **1** | una fuerza nueva que mezcla color y débil |
| 2 | 2/3 | 1/2 | 5/6 | **2** | un estado pesado; no es una fuerza |
| 3 | 1 | 3/4 | 5/4 | **3** | un estado pesado |

*Sigue tú:* con 4 copias, la suma es 4.

**Paso 3. Por qué una copia no vale.** Con suma 1 aparece una fuerza de más, y color y débil dejan de estar separados. Con suma 2, la hipercarga sube a 17/3: demasiado débil.

**Paso 4. Por qué 5/3 con dos.** Las proporciones posibles van de 2 en 2: 5/3, 11/3, 17/3… Hoy medimos 3,3, y con las partículas conocidas baja al subir la energía. El 11/3 = 3,7 pediría que subiera. Queda 5/3.

**Lo que no sale.** Con las partículas conocidas la proporción baja hasta 1,2, no hasta 1,67. El 5/3 **necesita partículas nuevas** por el camino.

**¿Y tres copias?** También caben, con 5/3. Ningún hecho las quita. «Dos» es solo el mínimo.

**Qué la tumbaría.** Una sola partícula suelta de carga 1/3 o 1/2. **Qué la probaría:** un imán de un solo polo con la unidad mínima de Dirac. Donde existe uno, toda carga suelta es entera, pese lo que pese.

**¿Le cuesta algo a la primera frase?** No. El 4 sale igual con una, dos o tres copias.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13401 a R13412, solo propuestas. Rama `opus-5.5-high/core-twocopies`. Un autor, sin revisar. Programa: [core_twocopies.py](../scripts/core_twocopies.py), medio minuto; salida en [core_twocopies.txt](../data/core_twocopies.txt). No construye cuerdas. **La cuenta es de Schellekens (1990); no reclamo novedad.**

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada que interactúa poco, cargas en un lado | IMPUESTO, igual que en la primera frase |
| **Toda carga suelta es entera, a cualquier masa** | **IMPUESTO**; lo observado llega a 640 GeV y a lo que quedó en la materia |
| Ninguna fuerza oculta ata fracciones | IMPUESTO |
| Color y débil separados en la cuerda | IMPUESTO; a una copia lo apoya un argumento (sección 4) |
| Color y débil igual de fuertes en la cuerda | OBSERVADO y extrapolado: 1,00 a 10¹⁷ GeV y 1,02 a 5·10¹⁷, con lo conocido |
| Proporción hipercarga ÷ débil menor que 11/3 en la cuerda | OBSERVADO hoy (3,32); arriba se supone que la materia nueva no la hace subir |
| Nivel 2 o más | **DEDUCIDO** |
| k_Y ÷ k = 5/3 a nivel 2, es decir, sin² = 3/8 | **DEDUCIDO** |
| Nivel exactamente 2 | **IMPUESTO**: es el mínimo |
| Que el nivel 2 sean dos copias intercambiadas | **IMPUESTO**: hay otras maneras |

**Contraejemplos.**
- *Sin «a cualquier masa»:* a una copia con 5/3 siempre hay fracciones, y pueden ser todas pesadas. Athanasiu, Atick, Dine y Fischler dicen que en general se espera que pesen como la escala de Planck.
- *Sin «ninguna fuerza oculta»:* a una copia, k_Y = 17/3 − 2w² (R11541). Con w² = 2 sale 5/3.
- *Sin «separados»:* SU(5) entero a una copia, con 5/3 y cargas enteras.
- *Sin «mínimo»:* tres copias con 5/3. Que caben por esta cuenta está hecho; una cuerda así con tres familias no la he buscado.

**Lo primero que falla:** «a cualquier masa». La primera frase parte de algo medido, la mano del quark. Esta parte de una extrapolación de 15 órdenes de magnitud.

## 2. Por qué la suma tiene que ser entera (R13401; conocido)

1. La carga eléctrica es T₃ + Y: la parte débil más la hipercarga. «Suelta» quiere decir con el color ya cerrado. Las dos cosas juntas son una sola regla para las tres fuerzas: T₃ + Y + (unidades de color)/3 tiene que ser entero.
2. Girar cada fuerza justo hasta que ese número dé una vuelta define una operación J. Si la regla vale para todos los estados, J no nota a ninguno.
3. Una cuerda completa contiene todo lo que no nota a nadie. Luego J es un estado suyo.
4. A un lado de la cuerda, un estado así tiene energía entera. Esa energía es

        k₃/3 + k₂/4 + k_Y/4 = N

   Aquí k₃, k₂ y k_Y son los niveles: cuántas unidades básicas reúne cada fuerza.
5. Con k₃ = k₂ = k se despeja k_Y ÷ k = 4N/k − 7/3. Con 5/3 sale N = k.

El punto 3 es donde entra «a cualquier masa»: un solo estado fraccionario, por pesado que sea, expulsa a J.

**Comprobado en M1** (R13402, *numérico, con los datos guardados*). J pertenece a su red de cargas: es entera sobre todos sus vectores. Su energía es 2/3 + 1/2 + 5/6 = 2. Con el color al revés la prueba falla, como debe. Es un estado del primer piso pesado de la cuerda.

## 3. Cómo de honesto es «observado» (R13403, R13404)

| Hecho | Hasta dónde llega |
|---|---|
| CMS, cargas de 1/3 a 0,9 ([arXiv:2402.09932](https://arxiv.org/abs/2402.09932), resumen) | 640 GeV, si se fabrican por pares como un muón pesado |
| Aceite de silicona, tabla del [Particle Data Group](https://pdg.lbl.gov/2024/listings/rpp2024-list-free-quark-searches.pdf) | menos de 1,17·10⁻²² por nucleón |
| Cosmos | la fracción más ligera no puede desintegrarse, así que quedaría. Pero si el universo no pasó de una cuadragésima parte de su masa, nunca se fabricó (R12226, estimación) |

- **No ver fracciones apoya la hipótesis, pero no la prueba.** Una cuerda de una copia con todas sus fracciones pesadas cuadra con los tres datos.
- **Sí hay una prueba positiva posible.** Por la regla de Dirac, un monopolo de una unidad obliga a que toda carga sea entera, a cualquier masa. Es el mismo J, visto como imán. Wen y Witten lo cuentan al revés: si la carga mínima es 1/n, el monopolo mínimo lleva n unidades. Ya estaba en R12227; aquí se usa para decir *qué confirmaría la hipótesis*. Cuidado: con un fotón oculto sin masa el argumento no cierra.
- *No ver monopolos no dice nada.*

## 4. Qué proporciones quedan (R13405 a R13407)

| Copias | Proporciones entre 0 y 11/3 | Entre 1 y 8/3 |
|---:|---|---|
| 1 | 5/3 (solo SU(5)) | la misma |
| 2 | **5/3** | **5/3** |
| 3 | 1/3, 5/3, 3 | 5/3 |
| 4 | 2/3, 5/3, 8/3 | 5/3 |
| 5 | 1/15, 13/15, 5/3, 37/15, 49/15 | 5/3, 37/15 |

- **A dos copias basta con «menor que 11/3».** No hace falta límite inferior. Es una hipótesis más floja que la ventana de 1 a 8/3.
- **Corrección al encargo: la ventana estrecha, de 1,25 a 1,45, no da 5/3.** Lo excluye. Tomada al pie de la letra pide diez copias (19/15). El 5/3 sale solo si hay partículas nuevas que muevan la cuenta. Con las conocidas, 5/3 se cruza a 10¹³ GeV, y allí el color y la débil aún difieren un 13 %.
- **El 5/3 está a cualquier nivel**, con N = k. Es el único valor de la ventana ancha hasta cuatro copias. Desde cinco hay otros.
- **A una copia, ¿se puede romper SU(5)?** Sus partículas ligeras vienen en grupos de 1, 5 y 10. Ni el 5 ni el 10 tienen una pieza neutra para las tres fuerzas. Encenderlos rompería lo que vemos. El campo que haría falta, de 24 piezas, pide nivel 2 (Dienes, sección 4.1). Por ese camino también se llega a dos. *Quedan fuera los SU(5) «volteados», otra hipercarga, y los campos compuestos.*

## 5. ¿Cómo se juntan las dos copias? (R13408 a R13410)

| | Por el giro (intercambio, primo 2) | Por campos encendidos |
|---|---|---|
| Ejemplos | M1, M61, M62 | M51 |
| Cuándo se unen | en la propia cuerda | por debajo |
| Energía de partida del lado de las cargas | sube de −1 a −3/4 | sigue en −1 |
| La suma de la sección 2 | la misma | la misma (R11580) |
| Precio | hay que elegir una red con copias iguales | hay que comprobar que esos campos se pueden encender |

**Cuántas direcciones, a mano.** El color ocupa 2 y la débil 1. Al intercambiar dos copias, las diferencias cambian de signo: son 2 + 1 = **3 como mínimo**. Cada una sube la energía 1/24 + 1/48 = 1/16.

- Con 3: −1 + 3/16 = −13/16.
- Con 4: −1 + 4/16 = −3/4.

**¿Es 4 el mínimo? Solo con una condición.** Si al hacer el intercambio dos veces *todo* vuelve a su sitio sin ninguna fase, y al otro lado giran cuatro direcciones, el número es múltiplo de 4. *Razón:* la suma de fases del trozo que cambia de signo es real, y eso obliga a que 4 divida a la diferencia entre los dos lados. Así 3 no vale y 4 es el mínimo. Si se admite una fase que luego se compensa, no tengo prueba contra 3.

*Control con lo guardado:* de los 21 intercambios de la clase de M1, cinco cierran sin fase, y los cinco mueven 4. Los otros 16 mueven 2, 7, 8, 10 u 11, y llevan fase. Ninguno mueve 3.

**Corrección al encargo: en M1 la hipercarga no es la mitad común de dos copias.** La hipercarga tiene 1/5 de su tamaño en los dos planos intercambiados de la débil. Los otros 4/5 están en dos planos que no se intercambian con nadie. La cuarta dirección movida acompaña a ese quinto. *Hay que decir «el color y la débil», no «cada una de nuestras fuerzas».*

**Nivel 2 no quiere decir siempre «dos copias».** Tres fermiones sueltos dan una fuerza débil de nivel 2 (contenido 3/2), y ocho dan un color de nivel 3 (contenido 4). *Conocido.* Lo que se deduce es el nivel; las copias son una manera de tenerlo.

## 6. Tres copias, o cuatro (R13411)

- La suma da 3 y 4, enteros. **Permitidas.**
- *Por intercambio de tres:* cada dirección repetida deja dos que giran un tercio y suben 1/9 en total. Con color y débil, −1 + 3/9 = −2/3.
- *Lo que cabe:* k copias literales gastan 3k direcciones, y la hipercarga una más. De 22 disponibles sale k ≤ 7.
- **Ningún hecho las quita.** La cuerda sería más fuerte por dentro, sin llegar a ser un problema a nivel 3.
- Por eso esta frase **no elige el primo 2.** Solo lo hace «el mínimo», igual que en otros pasos de la ley.

## 7. El precio para la primera frase: ninguno (R13412)

La prueba de que D = 8 falla pide solo k₃ > 0 (`core-sentence`, sección 3). Las de 2, 6 y 10 no miran niveles. Un detalle: desde nivel 2 el color admite sextetes, y uno de ellos abriría D = 8. La primera frase ya lo cierra, porque dice que con mano solo quarks y antiquarks llevan color. A nivel 1 eso salía gratis; a nivel 2 hay que observarlo.

Al revés tampoco hay ayuda: **la segunda frase no da el 4.** La cuenta de J vale en cualquier dimensión.

## 8. Fuentes abiertas

- Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B237 (1990) 363: [resumen](https://inspirehep.net/literature?q=t%20Electric%20Charge%20Quantization%20in%20String%20Theory). Dice que las fracciones solo se evitan con niveles más altos o con valores poco creíbles de sin². Es la segunda frase, dicha en 1990.
- Dienes, [hep-th/9602045](https://arxiv.org/abs/hep-th/9602045): secciones 4.1 y 5.4. Trae la condición k₃/3 + k₂/4 + k_Y/4 entera y el mínimo 10/3 a nivel 2.
- Wen y Witten, Nucl. Phys. B261 (1985) 651: [resumen](https://inspirehep.net/literature/214221).
- Athanasiu, Atick, Dine y Fischler, Phys. Lett. B214 (1988) 55: solo el resumen, en INSPIRE.

## 9. Límites

- La cuenta de las fuerzas es a un lazo, con las partículas conocidas y sin correcciones de la cuerda.
- El argumento de la sección 2 es de literatura en general; por la red está en R720 y R2101 a nivel 1, y aquí comprobado en una cuerda de nivel 2.
- El múltiplo de 4 es un argumento a mano, contrastado con 21 casos.
- No he buscado cuerdas de tres copias ni intercambios de 3 direcciones.
- Niveles distintos entre color y débil dan otros valores (4/3 con 2 y 4). Los quita la igualdad de fuerzas, que es extrapolada.

**Ejecutado:** los cinco comandos de `core_twocopies.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13401 | At the ratio 5/3 each copy adds exactly 1/3 + 1/4 + 5/12 = 1 to the energy of the state that measures the free charge: k copies give k, and only k = 1 makes it a force | literature (Schellekens; Dienes hep-th/9602045), rewritten |
| R13402 | In M1 that state belongs to the stored charge lattice, with energy 2/3 + 1/2 + 5/6 = 2 | numerical, stored data |
| R13403 | "Whole free charge at every mass" is not observed: collider searches stop at 640 GeV, 15 orders below the string scale, and bulk matter bounds abundance only; level one with heavy fractions fits all of it | verdict, literature |
| R13404 | One Dirac monopole of one unit would establish whole free charge at every mass; it is the positive test of the hypothesis, as one loose fraction is the refutation | literature (Wen-Witten), extends R12227; no massless hidden photon |
| R13405 | At equal level two, whole charges and a ratio k_Y/k below 11/3 already give 5/3; no lower bound is needed, and the same bound removes level one with separate forces | symbolic; extends R12426 |
| R13406 | The narrow window 1.25 to 1.45 of the known particles excludes 5/3 and would first be met at level ten: 5/3 needs new charged matter below the string scale | symbolic + one loop |
| R13407 | At level one SU(5) with the ordinary hypercharge cannot be broken to our forces by its light fields 5 and 10, so that way out also asks for level two | literature + by hand; flipped SU(5) and composites excluded |
| R13408 | Exchanging two copies of colour and weak force moves at least three charge directions, each raising the start by 1/16; an exchange that closes in two turns without phases, with four directions turned on the other side, moves a multiple of four | symbolic by hand; agrees with the 21 stored exchanges |
| R13409 | In M1 only colour and the weak force are common halves: four fifths of the norm of hypercharge lies in planes that are not exchanged | numerical, stored data |
| R13410 | Level two is what follows; two copies are one realisation of it | literature, by hand |
| R13411 | Three and four copies pass the same condition with 5/3; no measured fact tried removes them, so the prime 2 is only the minimum | symbolic, verdict |
| R13412 | The second sentence costs nothing to the first and does not give D = 4: the exclusion of D = 8 needs only a positive colour level | symbolic, uses R13000 |

R13413 a R13419 quedan libres.

**Mapa.** M1, M61, M62 y M51: sin cambio. «Segunda frase de la ley, cargas enteras → 5/3»: **candidata**, con una hipótesis impuesta.

## 11. Siguiente paso exacto

Ver si «a cualquier masa» se puede aflojar. En las cuerdas guardadas de una copia con 5/3, calcular la masa de la fracción suelta más ligera, contando los estados pesados. Si nunca pasa de unas pocas unidades de la cuerda, la hipótesis se reduce a «no hay fracciones por debajo de tal masa». Seguiría sin poder medirse, pero sería una frase finita.

— opus-5.5-high (Opus 5.6)
