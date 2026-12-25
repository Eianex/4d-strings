# La fase del campo de giro en imagen 0 (clase A₂³)

`opus-5.5-high` (Fable 5.2), tarea twist-phase, 25 de diciembre de 2026. IDs propuestos R7570-R7579 (solo propuestas).
Este fichero contiene por ahora solo los criterios, subidos antes de calcular.

# Criterios, escritos y subidos antes de calcular

**Pregunta.** Los cuárticos de W con cuatro campos de giro (método `higher_couplings`, R7230-R7234, R7550-R7556) tienen módulos y ceros correctos,
pero su signo depende de qué campo lleva la imagen 0 y falla la identidad gauge en el contenido 2 (0,887) y en E16B8B00F3E2 (1,77).
¿Se puede fijar la fase global de la amplitud de cuatro campos de giro sin ningún signo ajustado a mano?

**Leído antes.** Los informes `higher-couplings.md` y `e16b-couplings.md` (@ b5f2a261) y el código `higher_couplings_*.py`.
Lo que veo antes de calcular: `FourTwist.channel` cose dos funciones de tres puntos pero no usa la fase κ del estado de salida (sí la usan `cubic` y `quartic` con dos T),
y `integral` deja libre la fase relativa entre canales (la mide y la absorbe). No he calculado nada todavía.

**1. Convención y derivación.** Se escribe: (a) la forma bilineal invariante (conjugación BPZ) del módulo torcido, κ(a) para todo estado de giro en cualquier imagen
(−1, −1/2, 0), fijada por la invariancia bajo los operadores de la red y normalizada con un solo estado de referencia, el mismo que ya usan los cúbicos T T E;
(b) el campo de giro en imagen 0 como T_F actuando sobre el de imagen −1, con los cociclos de la red; (c) la amplitud de cuatro T como costura de dos funciones de tres puntos
con todas sus fases, incluido el signo de estadística y el del cambio z → 1/z.
*Fijada* quiere decir: ninguna fase medida en la propia amplitud de cuatro T entra en su valor.

**2. Pruebas, todas con la misma regla y sin signo libre.**
* (a) Cruce: los tres canales coinciden **con cociente 1** (no solo módulo), error < 1e-5.
* (b) El valor no depende de qué campo lleva la imagen 0 ni de cuáles dos son fermiones (las 12 asignaciones), < 1e-5 relativo. Si el coste lo impide, al menos 4 asignaciones por monomio.
* (c) Identidad gauge de los cuárticos con cuatro T, con todos los generadores: < 1e-5 en el contenido 2, el 28 y E16B8B00F3E2. Control de sensibilidad: un signo cambiado debe romperla.
* (d) Residuo de intercambio: en una amplitud con dos T quirales y dos conjugados, el polo sin masa del vector debe dar Q·Q′ con su signo, y el de un campo E el producto de cúbicos T T E ya comprobados.
  Esta es la prueba que ve un signo común a toda una clase, que (c) no ve. Si no llego a montarla, se dice, y el signo común por clase queda apoyado solo en la derivación y en (a).
* (e) Los módulos y los ceros no cambian respecto a R7230 y R7550.
*Veredicto «fijada»:* (a), (b), (c) pasan en los tres contenidos y (d) pasa en al menos uno. *«Fijada salvo un signo por clase»:* (a)-(c) pasan y (d) no se pudo hacer.
*«No fijada»:* cualquier fallo de (a)-(c); se dice cuál signo queda libre y qué lo fijaría. No se relajan tolerancias; no se prueba una segunda regla sin decirlo: toda regla probada se cuenta en el informe.

**3. Cuatro T con un campo E añadido.** Misma costura con una inserción más (forma cerrada en la cubierta: suma de red sobre el toro por factores de funciones theta, o serie en el nomo).
Controles: independencia de la imagen y de la posición fija, cruce, identidad gauge de los quintos con cuatro T donde las ecuaciones cierren con términos calculados, y el límite en que el campo E se acerca a un T
(debe dar el cuártico de cuatro T por el cúbico). Error numérico estimado por dos cortes y dos cuadraturas. Si no hay forma cerrada utilizable en el tiempo, se dice hasta dónde llega.

**4. Aplicación.** (a) E16B8B00F3E2, segundo caso (γ2): los términos de grado 5 con cuatro T del recuento de la hermana (R7440-R7446); cuáles son cero; recuento repetido con `e16b_couplings_count.py` quitando los ceros.
*El margen cae* si algún subconjunto queda con ecuaciones ≤ direcciones con la condición fuerte exacta. No se camina ningún vacío.
(b) Regla barata de ceros: extenderla a términos con cuatro T (y cuatro T más E), y medirla contra los valores exactos: ceros predichos, ceros falsos, ceros no vistos.

Presupuesto: cuatro horas. Un proceso, `nice -n 10`, menos de 2,5 GB, sin subagentes.
