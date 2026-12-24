# Contenidos 16 y 18 de a2cubed: ¿protón protegido y además fuerzas, top y familias?

`opus-5.5-high` (Opus 5.6), tarea a2cubed-16-18, 24 de diciembre de 2026. En curso. IDs R7090 a R7109, solo propuestas.

## Resultados parciales

* **El 16 cae por las fuerzas:** fallo mínimo 2,7 en 1/α con todas las masas libres. *Symbolic a un lazo.*
* **El 18 cae por el top:** ningún Q u H_u hasta un vev, con los 103 campos neutros encendidos; hay a dos. El bottom sí es cúbico. *Numerical, exacto en las reglas.* Las fuerzas casarían con 3 masas elegidas.
* En el 18, trialidad bariónica plana con neutrinos de Majorana para las tres familias; hexalidad, no: D = 0 deja dos U(1) de más. *Numerical.*

---

# Criterios, escritos antes de calcular

**Entrada.** Contenido 16 (orden 0, torsión 2) y 18 (orden 0, torsión 1), los de `data/a2cubed_proton_scan.jsonl`. «Orden n»: n vevs además de los campos nombrados. Coeficientes por encima del cúbico, al azar: un orden es una cota inferior y «prohibido» vale siempre.
De barato a caro. Las pruebas 1 a 4 se hacen en los dos aunque alguna falle, porque son baratas y dan la tabla; la 5 solo si 2 y 4 no fallan claramente.

1. **Simetrías.** Órdenes 2, 3 y 4 de la lista de a2cubed-proton, rehechas; orden 6 como producto de uno de orden 2 y otro de orden 3, **todos** los pares con masas, rango (3, 3, 3) y planitud conjunta; orden 9 si cabe en 10 minutos por contenido.
   Para cada clase: udd, QLd, LLe, LH_u, QQQL, uude, QQu*e*, QLu*d*, y Majorana LLH_uH_u por familia. *Pasa* con un punto D = 0 exacto, solo el Modelo Estándar, y udd, QQQL, uude prohibidos. Hexalidad encontrada o no, con lo cubierto.
2. **Top.** Cúbicos Q u H_u con todas las reglas y su y_t en unidades de g. *Pasa* con un H_u que dé exactamente una familia pesada con y_t ≥ 0,3 g. Sin cúbico: *falla*, salvo que un término de un vev dé y_t ≥ 0,3 g con los vevs de un punto plano real (|v| ≤ 0,3). Se dice si el bottom se une al mismo Q y a qué orden.
3. **Yukawas y masas.** H_d separado por su carga bajo la simetría guardada (si H_d y L llevan la misma carga, se dice y se toma la mejor combinación); álgebra con precisión alta, sin contar ruido.
   *Pasa* si todos los pares extra pesan con ≤ 8 vevs, el H_u ligero es el del top, y bottom y tau tienen orden ≤ 2. Protección del H_u: programa lineal de cargas sobre μ a todo orden.
4. **Fuerzas**, un lazo, k = (2, 2, 10/3): (a) menor fallo en 1/α con una masa libre por copia, m_S de 10³ a 10¹⁵ GeV, con y sin color ≥ 10¹⁶ GeV, sin y con los umbrales de la clase; (b) menor número de copias con masa puesta a mano para fallo ≤ 0,5 y la ventana de m_S.
   *Pasa* con (a) ≤ 0,5 y (b) ≤ 4. *Falla claramente* si (a) > 0,5 en toda m_S también con umbrales. En medio: «solo con masas elegidas».
5. **Vacío.** V mínimo en todos los neutros pares, F = D = 0 hasta grado 6 o 7, varios sorteos; después espectro ligero, jerarquía y neutrinos. Unidad de vev: 1/√α′ = 1,4·10¹⁸ GeV.

**Veredicto** por contenido: *candidato* (pasa 1 a 4), *solo con masas elegidas*, o *cae* con la primera prueba que falla.
