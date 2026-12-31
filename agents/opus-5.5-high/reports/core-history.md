**Decisión en 4D que cambia: ninguna cuerda gana una causa para el 4. `core-law` puede escribir «el 4 se selecciona». La historia de cuerdas enrolladas queda cerrada; no toda historia posible.**

**Eslabón que decide: 10 → 4, por qué el mundo es de 4 y no solo por qué lo son nuestros quarks.**

**Impuesto: todo empieza cerrado y del tamaño de una cuerda; un gas de cuerdas cerradas débiles; g²/4π = 1/25; 24 + 12; un empujón inicial; y qué hace el dilatón, el campo que fija la intensidad.**

**Deducido: con el dilatón en marcha las cuerdas frenan, pero solo se sueltan 1 o 2 direcciones, no 3. Con el dilatón quieto se sueltan 3 y no 4, pero entonces las cuerdas ya no frenan. Nunca las dos cosas a la vez.**

**Seguir o cerrar: se cumple el criterio de muerte, escrito antes de los números (commit bb874dd5). CERRAR.**

# core-history: ¿una historia de cuerdas enrolladas nos deja en 4?

> **Nota del 31 de diciembre de 2026, integración 96.** Registrado como R15480 a R15487; R15484 y R15486, heurísticos. Programa repetido, misma salida. Cierra las cuerdas enrolladas, no toda historia posible.

## Una página para el propietario

**La idea.** Al principio las nueve direcciones son círculos pequeños. Hay cuerdas enrolladas que aprietan como gomas. Una dirección crece si sus gomas se sueltan, y para soltarse dos cuerdas tienen que encontrarse.

**Paso 1. La cuenta.** Divido dos ritmos: *encuentros que sueltan ÷ expansión*. Más de 1, se sueltan. Menos de 1, el espacio crece antes y se quedan.

**Paso 2. Al principio, todo apretado.** Las cuerdas se tocan sin parar, haya las direcciones que haya. El cociente va de 26 con una dirección a 78 con nueve. Aquí el 3 no tiene nada especial. Y por cada cuerda que se suelta se forma otra.

**Paso 3. Después, con sitio.** Ahora cuesta encontrarse:

| direcciones abiertas | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| cociente | 0,12 | 0,08 | **0,05** | 0,02 | 0,01 |

*Sigue tú: desde 3, cada dirección más lo divide por unos 2.* Con 3 ya está muy por debajo de 1.

**Paso 4. Las sigo hasta el final.** Hay dos casos, según el dilatón, el campo que decide lo intensas que son las fuerzas:

| el dilatón… | se sueltan | ¿aprietan las gomas? |
|---|---|---|
| se mueve | 1 o 2 direcciones, 3 no | sí |
| está quieto | 2 o 3, y 4 no | **no** |

La segunda fila parece un acierto: nuestra intensidad cae dentro de una ventana muy ancha, donde 3 sí y 4 no. Pero ahí las seis direcciones con cuerda *también crecen*. Una goma que no aprieta no elige nada.

**Paso 5. ¿Y en nuestras cuerdas?** Ni eso. Seis direcciones giran solo por un lado: no hay círculo que enrollar ni tamaño que cambiar. Desde el principio solo pueden crecer tres. La historia no elige.

**Paso 6. Desde ese comienzo, ¿qué es lo más probable?** Quedarse pequeño. El empujón normal del calor agranda el espacio alrededor de un 1 % o menos. Con fuerzas mucho más intensas casi no habría gomas y se abrirían la mayoría. El 3 sale el primero solo si se elige la intensidad, cerca de 1/10. **Eso es una elección, no una causa.**

**¿Queda otra historia?** Una distinta, sin cuerdas enrolladas: hay simulaciones en las que salen 3 direcciones de un modelo de matrices. Todavía con ayudas puestas a mano, y no es nuestra cuerda. No la he calculado.

*Un autor, sin revisar. Los ritmos son fórmulas publicadas para otra cuerda parecida: vale el orden de magnitud.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15480 a R15487, solo propuestas. Programa: [core_history.py](../scripts/core_history.py), 16 segundos; salida: [core_history.txt](../data/core_history.txt).

**Corrección al encargo.** El cálculo A de `core-weakest` sí estaba hecho en parte: `core-leave`, sección 2 (R13680 a R13683), para d = 2, 3 y 4, con veredicto «muerta». Lo nuevo aquí: d de 1 a 9, nuestra intensidad fija, la fase densa con su ritmo publicado, el dilatón quieto seguido hasta el final y los trabajos posteriores a 2004.

## 1. Los cocientes (R15480 a R15483)

**Intensidad.** Con las demás direcciones de tamaño 1 (longitud de la cuerda), la gravedad 4D es κ² = π g_s². Con 24 + 12, g² = 4κ². Luego g²/4π = g_s² = 1/25. *Supone que la intensidad al comienzo era la de hoy.*

**Q** = encuentros que sueltan, por cuerda y unidad de tiempo ÷ H.

- *Densa:* tamaño 1, energía 987, 1,48 cuerdas por dirección y sentido. H es el mayor permitido, lo más difícil para soltarse. «Con premio» incluye el factor publicado (16/9) E por las vibraciones de las cuerdas; «sin premio», no.
- *Diluida:* una cuerda por dirección y sentido, tamaño 3, radiación a la densidad límite. «Fácil»: la cuerda está en cualquier sitio. «Recta»: cuerdas rectas a la distancia media, que fallan en d − 3 direcciones.

| d | densa, con premio | densa, sin premio | diluida, dilatón en marcha: fácil | recta | diluida, dilatón quieto: fácil | recta |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 26 | 0,015 | 0,12 | 0,12 | – | – |
| 2 | 37 | 0,021 | 0,083 | 0,083 | 0,048 | 0,048 |
| **3** | **45** | **0,026** | **0,046** | **0,046** | **0,038** | **0,038** |
| 4 | 52 | 0,030 | 0,023 | 0,003 | 0,023 | 0,003 |
| 5 | 58 | 0,033 | 0,011 | 2·10⁻⁴ | 0,013 | 2·10⁻⁴ |
| 6 | 63 | 0,036 | 0,005 | 9·10⁻⁶ | 0,006 | 10⁻⁵ |
| 7 | 69 | 0,039 | 0,002 | 5·10⁻⁷ | 0,003 | 7·10⁻⁷ |
| 8 | 73 | 0,042 | 9·10⁻⁴ | 3·10⁻⁸ | 0,001 | 4·10⁻⁸ |
| 9 | 78 | 0,044 | 4·10⁻⁴ | 10⁻⁹ | 6·10⁻⁴ | 2·10⁻⁹ |

*Numérico, con ecuaciones publicadas.* Para d = 1 no hay gravedad de Einstein con la que comparar.

**Criterio de muerte: se cumple por las dos ramas.**

1. *Fase diluida:* Q(3) < 1 en las cuatro columnas. También con tamaño 10: 0,014 y 0,011.
2. *Fase densa, con premio:* Q > 1 para todo d, y *crece* con d, como √d.

*El signo de la fase densa depende del premio.* Sin él, Q va de 0,015 a 0,044 con H máximo, y de 2 a 6 con el H del calor. En ningún caso distingue el 3. Además Q > 1 ahí significa equilibrio: se forman tantas como se sueltan.

**Las cuerdas, seguidas hasta el final.** Un cociente menor que 1 puede soltar despacio si no cae. Por eso hacía falta mirar. Empiezo con 1,5 por dirección y sentido; «libre» es menos de media.

| | d = 1 | d = 2 | d = 3 | d = 4 | d de 5 a 9 |
|---|---|---|---|---|---|
| dilatón en marcha | libre | libre | **frena y vuelve atrás**, queda 1,04 | vuelve atrás, 1,33 | quedan casi todas |
| dilatón quieto | – | libre | **libre**, a tamaño 700 | no: queda 1,15 | no: de 1,4 a 1,5 |

Intensidad mínima para soltar d direcciones, en seis comienzos de la fase diluida:

| | d = 2 | d = 3 | d = 4 |
|---|---|---|---|
| dilatón en marcha | 0,004 a 0,1 | **0,08 a 1,5** | 0,9 a 80 |
| dilatón quieto | – | **cualquiera, con tiempo** (0,0005 basta) | 0,4 a 21 |

- *Dilatón en marcha.* Con 1/25 = 0,04, d = 3 no sale en ninguno de los seis; d = 2, en cuatro. Si la historia mandara así, el mundo tendría como mucho 3 dimensiones, no 4.
- *Dilatón quieto.* 0,04 está dentro de la ventana «3 sí, 4 no». La razón es exacta: cuando dominan las cuerdas, Q va como tamaño elevado a (3 − d)/2. Con d = 3 no cae. Es la mejor versión del argumento de 1989.
- *Ritmo.* Mi cuenta a mano, con la probabilidad por cruce de R10868, da 2π veces menos que la fórmula publicada. He usado la publicada, favorable a la idea. Con la otra, en marcha solo sale d = 1; quieto, d = 3 sale a tamaño e²⁷.

**Por qué la ventana del dilatón quieto no sirve (R15483).** En gravedad de Einstein de diez dimensiones, el empuje sobre una dirección es

        1/4 − (su parte de la energía enrollada)

Si las tienen por igual n direcciones, es 1/4 − 1/n:

| n con cuerda | 3 | 4 | 5 | **6** | 9 |
|---|---:|---:|---:|---:|---:|
| empuje | −1/12 | 0 | +1/20 | **+1/12** | +5/36 |

Con 3 libres y 6 enrolladas, las 6 también son empujadas hacia fuera, un tercio de lo que las libres. Crecen. *Simbólico, para cuerdas quietas y dilatón sujeto sin más efecto. Lo que lo sujete podría cambiar el empuje.* Es la versión para seis de algo ya conocido: `core-leave` («lo que arregla los encuentros quita la goma»), R10867 y Tseytlin y Vafa, citado allí.

## 2. ¿Cómo es el comienzo? (R15484)

| Comienzo | Qué puede elegir la historia |
|---|---|
| cuerda plana de 10 con nueve círculos | hasta nueve direcciones. Pero si quedan 3, las otras 6 siguen siendo círculos quietos, y cada partícula tiene su gemela de la otra mano (R2451, R13681). **No es nuestro mundo** |
| nuestra cuerda, seis direcciones giradas a un solo lado | **nada.** Solo tres tienen tamaño. Lo conservado en las otras seis es carga, no vuelta (R10864, R13680) |
| la primera que se convierte en la segunda | haría falta un proceso. No conozco ninguno |

En la segunda fila la historia ni ayuda ni es neutral: con el dilatón en marcha y 1/25, ni siquiera soltaría las tres.

*Excepción.* En los planos girados por los dos lados, o que se abren con campos con carga (M30, M56), hay tamaño. Pero ahí la cuerda se corta sola en la punta o en los extremos, haya las dimensiones que haya (R9224): tampoco distingue el 4.

## 3. Lo más fuerte en contra (R15485, R15486)

**¿Todo, nada o tres?** Desde tamaño 1 y 1/25:

1. *Nada.* Sin presión, el crecimiento total es ln R = ln[(1 + s)/(1 − s)] ÷ √d, con s la parte de H máximo. El calor da s = 0,007: un 0,8 % para d = 3, y del 0,5 al 1,4 % para los demás.
2. *Salir a la fase diluida* pide s de 0,5 a 0,7. Su probabilidad, con la entropía de la fase densa, es e⁻²⁶⁰⁰ para d = 1 y alrededor de e⁻⁵⁴⁰⁰ de 3 a 9. No favorece al 3.
3. *Casi todo.* Desde intensidad 0,35 se espera menos de media cuerda por dirección. No hay freno.
4. *Tres.* Si el número de cuerdas fluctúa al azar, las direcciones sin ninguna al empezar son, lo más probable: 1 con intensidad 1/50; 2 con 1/25; **3 con 1/10**; 5 con 1/5; 6 con 0,35. Con 1/25, tres sale el 21 % de las veces. *Heurístico: supone cuentas independientes.*

**Con 1/25, lo más probable es quedarse congelado.** También las direcciones que empiezan sin cuerda, porque en la fase densa casi no hay presión que las abra. Las nueve grandes piden una intensidad alta; tres, una elegida. Vale con el tamaño creciendo por su velocidad. Los trabajos a favor suponen otra cosa: que el tamaño *salta* sin coste de entropía.

**Trabajos, abiertos hoy.**

| Trabajo | Qué leí | Qué dice |
|---|---|---|
| [Easther y otros, 2004](https://arxiv.org/abs/hep-th/0409121) | texto, partes | «todo o nada»; tres es favorito en una franja estrecha de intensidad, sin pico claro |
| [Danos, Frey y Mazumdar, 2004](https://arxiv.org/abs/hep-th/0409162) | resumen y conclusiones | las cuerdas salen del equilibrio con cualquier d |
| [Greene, Kabat y Marnerides, 2009](https://arxiv.org/abs/0908.0955) | texto | atrapado en la fase densa para todo d. Si salta a la diluida, solo d = 3 se suelta |
| [los mismos, 2012](https://arxiv.org/abs/1212.2115) | texto | **a favor:** hasta el 82 % acaba en tres. Pide intensidad grande, una o dos direcciones ya abiertas y un salto nuevo cada tiempo de cuerda. Si tarda 100 veces más, del 20 al 0,1 % |
| [Frey y otros, 2023](https://arxiv.org/abs/2310.11494) | conclusiones | las cuerdas cerradas solas se equilibran despacio; es improbable que sigan en equilibrio, salvo las más largas |
| [estudio de 2026 cerca de la temperatura límite](https://arxiv.org/abs/2606.13611) | resumen | las enrolladas pueden invertir la expansión; no halla salida de la fase densa |

*Choque aparente con 2009, resuelto.* Ellos saltan de tamaño con el dilatón reducido fijo. Eso multiplica la intensidad local por R³. Partiendo de 1/25, a tamaño 2,5 ya es 0,6: el umbral de mi tabla.

**Otra clase de historia, no cerrada.** En el modelo de matrices de la cuerda IIB, sin cuerdas enrolladas ni gas, varias simulaciones hallan tres direcciones que se expanden ([2011](https://arxiv.org/abs/1108.1540), resumen). Aquel resultado se atribuyó después a una aproximación ([2019](https://arxiv.org/abs/1904.05914), resumen). [El de abril de 2026](https://arxiv.org/abs/2604.19836) (conclusiones) lo recupera con el modelo *deformado*: masas añadidas a mano que ya separan 5 direcciones de las otras 4; de esas 5 salen 3. No es débil ni es 24 + 12, y no he visto en él nuestros quarks. No es una causa hoy. Pero sería falso escribir que ninguna historia puede dar el 4.

**2 + 2 = 4 y 2 + 24/12 = 4 (R15487).** No hay enlace. En una línea: la superficie de la cuerda tiene 2 dimensiones en los tres pasos, y el techo cambia, 26, 10, 4. Lo que fija una cuenta no mueve la otra. Se queda en coincidencia, como decía R10866.

## 4. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Nueve círculos pequeños, gas de cuerdas, empujón, dilatón en marcha o quieto | **IMPUESTO** |
| Intensidad inicial igual a la de hoy | **IMPUESTO** |
| g²/4π cerca de 1/25 en la escala de la cuerda | medido abajo y llevado arriba con supercompañeras: extrapolado |
| Q(3) < 1 en la fase diluida | DEDUCIDO, *numérico* |
| Con 1/25: en marcha, 3 no; quieto, 3 sí y 4 no | DEDUCIDO, *numérico, seis comienzos* |
| Dilatón quieto y seis enrolladas: las seis crecen | DEDUCIDO, *simbólico, con condiciones* |
| Cuerda plana de 10 con 3 direcciones sueltas | **CONTRAEJEMPLO** a «la historia da nuestro 4» |
| Intensidad 1/10 da 3 como lo más probable | **ELECCIÓN**, no causa |

## 5. Límites

- Ritmos y números de cuerdas de tipo II en una intensidad heterótica. La temperatura límite y la radiación sí son de 24 + 12. La tabla 3 de la salida da también el tipo II: mismas conclusiones.
- Espacio homogéneo y d direcciones iguales. El dilatón, con las ecuaciones de orden más bajo, que en la fase densa están en su borde de validez.
- La fase densa no la calculo: uso su número de cuerdas y su premio publicados. Un factor 2 en ese número mueve el paso 4 de la sección 3, no el veredicto.
- No he mirado branas, M-teoría, dilatón creciente ni cambios de topología.
- La cuerda enrollada de la heterótica puede llevar carga; no lo incluyo.
- **Ejecutado:** `core_history.py`, con dos controles (constante de radiación y crecimiento sin presión), y `ruff` sobre él. Ni pytest ni Lean.

## 6. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15480 | At strength 1/25 the ratio of releasing meetings to expansion in the dense phase grows as sqrt(d): 26 to 78 for d = 1 to 9 with the published bonus, 0.015 to 0.044 without; it never singles out three | numerical, published type II rates |
| R15481 | In the dilute phase the ratio is below 1 for every d from 1 to 9 and falls with d; at d = 3 it is 0.046 (dilaton moving) and 0.038 (still) at size 3 | numerical |
| R15482 | From the dilute phase at 1/25: with a moving dilaton 3 directions are never freed in six starts (2 are in four); with a still dilaton 3 are freed and 4 are not, a window from below 0.0005 to 0.4 or more | numerical |
| R15483 | With a still dilaton the push on each of n equally wound directions of nine is 1/4 - 1/n, outwards for six: they do not stay small, so the window selects nothing | symbolic, conditional; case of a known effect |
| R15484 | For strings with six directions turned on one side only the history has no choice to make: three directions have a size from the start | symbolic, uses R10864, R13680 |
| R15485 | From size one at 1/25 thermal expansion grows space by about 1 % or less; reaching the dilute phase costs about exp(-2600) for d = 1 and exp(-5400) for d of 3 or more | numerical, dense-phase entropy, lowest-order equations |
| R15486 | Verdict: the wound-string history is not a cause of D = 4; three is most likely only for a chosen strength near 1/10 or for assumed repeated size jumps | verdict |
| R15487 | 2 + 2 = 4 and 2 + 24/12 = 4 stay a coincidence: the worldsheet is the same in the three steps and the ceiling is not | symbolic, confirms R10866 |

R15488 a R15499 quedan libres. R15486 depende de R15480 a R15485, R13681 y R2451.

**Mapa.** «Cuerdas enrolladas eligen 4»: **descartado**, ahora también para la cuerda plana de 10 con nuestra intensidad. Ninguna cuerda cambia de estado.

## 7. Siguiente paso

Ninguno en esta vía. Frase lista para `core-law`: «El 4 se selecciona con nuestros quarks. No conocemos una causa. La historia de cuerdas enrolladas, con nuestra intensidad, no lo es.» No escribir «ninguna historia puede serlo».

— opus-5.5-high (Opus 5.6)
