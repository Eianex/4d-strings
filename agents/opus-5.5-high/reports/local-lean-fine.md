# E62FC0CF2572, F7127FEAD9A5 y 5FFD60EB0115: las pruebas finas

`opus-5.5-high`, tarea lean-fine, 2026-12-25. En curso. IDs R7350 a R7359, solo propuestas.

# Criterio de aceptación, escrito antes de calcular

**Leído antes de escribirlo.** `wide2-filters` @ 48d359a6 (parcial, `numerical`): los tres tienen Z₃ exacta, top cúbico, fuerzas a un lazo con dos copias elegidas y D = 0. E62FC0CF2572: B + L − 2Y, 36 caracteres con recuento neto de N = 3.
F7127FEAD9A5: B + L − 2Y, 4 caracteres con neto 3 y 8 con neto 21. 5FFD60EB0115: trialidad bariónica, 2 caracteres, neto 27. Espectros con dos motores (`wide-check-all` @ c2567065). Todo eso es entrada, no hallazgo.

**Reglas y unidades: las de b8-hidden @ e6925535 y alist-hidden @ c27e1a94, sin cambios.** ε es el tamaño común de los vevs en 1/√α′ = 1,22·10¹⁸ g_st GeV; x = 1/α de la cuerda; m_S, la masa de las supercompañeras; «fallo», la mayor diferencia en 1/α; «orden k», un término con k vevs.
Programas de esas dos tareas sin reescribirlos; solo se añaden las entradas de los tres contenidos y las piezas que aquellos no tenían (vectores rotos con la carga de L, sextete, triplete débil, factor oculto SU(4)).
**Los órdenes salen de reglas de selección: son cotas, no masas.** Ningún vacío con esa simetría puede tener órdenes menores; puede tenerlos mayores.

**Control previo.** B8CDD4279DA2: Δ/k = −7,79886; −7,59485; −7,98617 a 10⁻⁵, sus órdenes de masa (d 2, 2, 2, 3, 7; L 1, 1, 2, 3, 3, 4; e 1, 1, 2; Q 1, 3; u 2) y su fallo a dos lazos con 0, 1 y 2 copias a mano a 10³ y 10¹⁰ GeV. Si algo no sale, no sigo.

**Clases.** Un representante por (tipo de Z₃, número de campos invariantes, neto de N). Deciden las de neto 3 en B + L − 2Y y todas las de trialidad. Las de neto 21 se dan como dato.

1. **Masas, lo primero.** Órdenes menores con todos los campos invariantes encendidos, hasta seis vevs, y hasta ocho lo que falte. Dos lecturas: H_u ligero cualquiera, y H_u ligero = uno del top cúbico. Los vectores rotos se comen sus pares.
   *Pasa* si todo par extra pesa con ocho vevs o menos en la segunda lectura. Cada par sin masa cuenta como una cantidad elegida.
2. **Neutrinos.** Recuento neto de N con el carácter usado. Con B + L − 2Y y neto 3: Dirac. Se da el orden menor de L H_u N y cuántas entradas independientes hay a cada orden, con el H_u del top.
   Un vacío serviría si el acoplo apareciera solo desde el orden k con ε^k ≤ 3·10⁻¹³ (m_ν ≤ 0,05 eV); se da ese k. *Avisa*, no elimina: el vacío puede apagar lo que la regla permite.
   En 5FFD60EB0115: a qué orden pesan los 27 singletes de más (N N′), cuántos quedan sin masa hasta el orden calculado, y si las reglas permiten masas de neutrinos por balancín. *Elimina* solo si quedan sin masa a todo orden más estados cargados bajo el ME; singletes sin masa son *aviso*.
3. **Umbrales.** Fórmula cerrada con sus controles internos (b del espectro = b de la función de partición a 10⁻⁶; regla quirales–vectores). Integral directa si cabe en memoria.
4. **Fuerzas a dos lazos** con esos umbrales, g_st ≤ 1,5, m_S de 10³ a 10¹² GeV, suelos 2,5 TeV con color y 1 TeV sin él, vectores rotos con masa U ε (orden uno, a un lazo).
   **Cuentan como elegidas** ε, m_S, cada copia puesta a mano y cada par sin masa permitida. *Pasa* con fallo ≤ 0,5 y tres elegidas o menos además de x.
   Se da la lista exacta de lo elegido, y 1000 sorteos de coeficientes entre 1/3 y 3 a un lazo. También una masa libre por tipo, que no decide. Con tres condiciones y tres elegidas un acierto no predice nada.
5. **Grupos ocultos.** Grupos, niveles, materia; máximo de condensados sin simetría; con cada clase, qué subgrupos regulares SU(2), SU(3) se pueden conservar con D = 0 y todo lo demás roto, y qué materia suya queda.
   *Hay carrera* si quedan a la vez dos factores que condensan con exponentes distintos. Informa; no elimina.
6. **m_t y m_h.** y_t = 2^(1/3) g en los dos primeros y 2^(1/6) g en el tercero según `wide2-filters`; lo recalculo. *Coincide* si el intervalo central de m_S toca un m_S que pase el punto 4; si solo con todos los errores, «en el borde».
7. **El grupo mayor de E62FC0CF2572 (y de F7127FEAD9A5).** Qué factor contiene a SU(2)_L o a Y; k_Y = 10/3 exacto como norma de la dirección que queda; qué vectores se hacen pesados, con qué carga y a qué escala (g|v| de los campos que los rompen, orden de ε);
   qué pares se comen; si los vevs que rompen el grupo son neutros bajo la Z₃ (combinada con el centro y el Cartan del grupo mayor), de modo que la Z₃ sobreviva; y si quarks y leptones ligeros vienen de multipletes mezclados.
8. **¿Es especial?** 1000 contenidos inventados por contenido, semilla 7350, 11 a 20 pares, tipos y órdenes sorteados de las listas propias, un lazo. Más del 10 % igual de bien: no distingue.

**Veredicto por contenido.** *Sobrevive* si pasa 1 y 4 y 6 coincide. *Sobrevive a medias* si pasa 4 con una hipótesis que digo. *No pasa* en otro caso. Vale para la torsión publicada y hasta ocho vevs; no dice que exista un vacío.
Si 1 y 4 eliminan un contenido, los puntos 5 a 8 se hacen solo si son baratos, y se dice.

**No se mira:** F = 0, vacíos concretos, ranking y cotas conjuntas de Yukawas (wide2-filters), otras torsiones, contenidos anteriores salvo el control.
