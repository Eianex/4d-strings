# C14C91A0588D, 36ABA3070535 y 9096D4D703C8: fuerzas ocultas, umbrales, tres fuerzas y número leptónico

`opus-5.5-high`, tarea alist-hidden, 2026-12-24. En curso. IDs R7160 a R7169, solo propuestas.

---

# Criterio de aceptación, escrito antes de calcular

**Leído antes de escribirlo.** El techo de `a2cubed-alist-walk` @ a62af656 (una sola autoría, sin comprobar) ya dice, con seis vevs o menos y todos los campos invariantes encendidos:
- con trialidad bariónica, en los tres contenidos, si el H_u del top cúbico queda ligero sobra al menos un par L sin masa. 9096D4D703C8 pierde además el rango 3 de los quarks up;
- C14C91A0588D no cae con la otra simetría, B + L − 2Y, que fuerza tres neutrinos derechos sin masa de Majorana.

Eso responde ya una parte de la pregunta. No lo repito como hallazgo: lo uso como control de mis órdenes. Lo que falta es si la trialidad cae del todo o solo cuesta una masa elegida más, y las pruebas de fuerzas, umbrales y grupos ocultos.

**Entrada.** Los tres contenidos de `a2cubed_wide.json` @ 294ba129, con su torsión. Programas de `local-b8-hidden` @ e6925535, sin reescribirlos. En los tres, el Modelo Estándar no es un factor aparte: la hipercarga toca raíces ocultas y hay vectores
con la carga del electrón que los vevs hacen pesados (2, 1 y 1 pares). Es la diferencia con B8CDD4279DA2.
Palabras y unidades, las de b8-hidden: ε es el tamaño común de los vevs en 1/√α′ = 1,22·10¹⁸ g_st GeV; x = 1/α de la cuerda; m_S, la masa de las supercompañeras; «fallo», la mayor diferencia en 1/α.

**Control previo.** B8CDD4279DA2 con estos mismos programas: Δ/k = −7,79886; −7,59485; −7,98617 a 10⁻⁵, sus órdenes de masa (d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3; e 1, 1, 2; Q 1, 3; u 2) y su fallo a dos lazos con 0, 1 y 2 copias a mano a 10³ y 10¹⁰ GeV. Si algo no sale, no sigo.

**Clases de simetría.** Un representante de cada clase del techo citado (tipo de Z₃, número de campos invariantes): trialidad bariónica con 0 singletes cargados de más, que es la pregunta, y B + L − 2Y en C14C91A0588D, aparte.

1. **Grupos ocultos.** Grupos, niveles, anomalías exactas; número máximo de condensados. Con cada clase: ¿queda algún grupo oculto que pueda condensar sin materia cargada bajo el Modelo Estándar? Es una cota por cargas.
2. **Umbrales.** Fórmula cerrada con sus controles internos (b del espectro igual a b de la función de partición a 10⁻⁶; regla quirales–vectores). Integral directa si cabe en memoria.
3. **Masas.** Órdenes menores posibles con todos los campos invariantes encendidos, con dos lecturas: H_u ligero cualquiera (como b8-hidden) y H_u ligero igual al del top cúbico. *Pasa* si todo par extra puede pesar con seis vevs o menos en la segunda. Los vectores rotos se comen sus pares e.
4. **Fuerzas a dos lazos**, con esos umbrales, g_st ≤ 1,5, m_S de 10³ a 10¹² GeV, suelos de b8-hidden (2,5 TeV con color, 1 TeV sin él). Los vectores de tipo e pesan U ε, orden uno.
   **Cuentan como elegidas**: ε, m_S, cada copia con masa puesta a mano y cada par sin masa permitida. *Pasa* con fallo ≤ 0,5 y tres elegidas o menos además de x. Se da la lista exacta de lo elegido y se dice que con tres condiciones eso no predice nada.
   También una masa libre por tipo, que no decide.
5. **m_t y m_h.** y_t = 2^(1/6) g o 2^(1/3) g según el contenido (tabla de a2cubed-filters-91; lo recalculo). *Coincide* si el intervalo de m_S central toca un m_S que pase el punto 4; si solo lo toca con todos los errores, «en el borde».
6. **Número leptónico** (solo trialidad): orden menor de Q L d, L L e y L H_u para los L que no son el H_d, y de L H_u N y N N. Son cotas inferiores del orden, no tamaños. Digo qué orden haría falta para los límites medidos con m_S = 3 TeV y con el m_S del punto 5. *Avisa*, no elimina:
   un vacío concreto puede prohibir lo que las reglas permiten.
7. **¿Es especial?** 1000 contenidos inventados por contenido, semilla 7160, 11 a 18 pares, tipos y órdenes sorteados de las listas propias, un lazo. Más del 10 % igual de bien: no distingue.

**Veredicto por contenido.** *Sobrevive* si pasa 3 y 4, y 5 coincide. *Sobrevive a medias* si pasa 4 con una hipótesis que digo. *No pasa* en otro caso. Vale para una torsión y hasta seis vevs; no dice que exista un vacío.
**No se mira:** F = 0, vacíos concretos (a2cubed-alist-walk), hexalidad (wide-hexality), comprobación de los espectros (wide-check: si halla un error, paro y lo digo).
