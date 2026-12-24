# Contenido 28 y rivales: ¿cambia algo si los vevs se miden en 1/√α′?

`opus-5.5-high`, tarea units-rerun, 2026-12-24. Los R-ID son propuestas. Resultados: pendientes.

# Criterio de aceptación, escrito antes de calcular

**Pregunta.** Tres informes convierten productos de vevs en GeV con M_s = 5,27·10¹⁷ GeV · g_st. `a2cubed-28-qqql` @ 1b8f1657 dice que la unidad de los vevs es 1/√α′.

1. **Unidad.** Derivar 1/√α′ de κ y g_st, y la escala de unificación de la misma fórmula, sin usar el 5,27·10¹⁷ como entrada. *Cierta* si el término de Fayet–Iliopoulos
   (FI) de los programas, 1/(48π²), sale en unidades de 1/√α′ y las dos escalas son distintas. Si no, se dice y se para. La normalización de la anomalía se comprueba con el espectro exacto del 28.
2. **Control.** Con la unidad vieja, el código tiene que devolver los números publicados: 0,01 en los fallos, los mismos recuentos, 0,01 en v. Si no, no hay comparación.
3. **Qué se rehace.** Masa = min(M_s, U · producto de vevs), con U = 1/√α′ y M_s de la unificación, las dos en el acoplo de cada punto. Límites, semillas, conjuntos y rejillas, los mismos.
   a. `a2cubed-flat`: fallo con ε común y con vevs del FI (100 sorteos), masas más ligeras, copias que hay que ajustar.
   b. `a2cubed-rank`: masas elegidas + ligeras de los diez contenidos y el 28, sobre los mismos conjuntos de vevs.
   c. `a2cubed-two-loops`: menor v con masas ≤ U v^k, m_S de 10⁹ a 10¹² GeV, y qué pasa con v = 0,2 a 0,4.
4. **Cambia una conclusión** si: (a) el fallo natural baja de 0,5 o el número de copias ajustadas deja de ser dos; (b) otro contenido necesita menos masas que el 28, o las mismas con menos pares;
   (c) aparece encaje con v ≤ 0,3 para alguna m_S ≥ 10⁹ GeV, donde antes no había.
5. **Aparte**, como sensibilidad y sin decidir nada: cada vev de más lleva también un factor g_st y un número de orden uno.
