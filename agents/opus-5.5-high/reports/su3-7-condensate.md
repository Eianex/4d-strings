# SU(3)⁷: qué masas puede dar el SU(3) oculto

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `su3-7-vacuum.md` y `su3-7-breaking.md`, los programas `su3_7_rules/lattice/exact/unique` y #857. Nada
ejecutado. A mano he visto: con r(W) = 1 (módulo 3), P_Z tiene r = 1 y sector impar, así que P_Z² está prohibido y P_Z⁴ parece permitido.

1. **Contenido oculto.** Con código: ¿están permitidos P_Z², P_Z³, P_Z⁴ por neutros del vacío S = {A, B1, D2, E2}? ¿Algún otro campo lleva carga de Z?
   Se trata el caso que salga (SU(3) con un adjunto: b = 6), no el SU(3) puro. El SU(3) puro (b = 9) se da solo como comparación.
2. **Cota de masas.** Para cada pareja extra, el doblete de Higgs y el top: el primer operador que deja la dinámica (tr P_Z², tr P_Z³, W^αW_α y potencias),
   por retículo, a todo grado. Tamaño máximo: escala de corte = escala de la cuerda, coeficientes ≤ 1, vevs ≤ 1. Es una cota *heuristic*, no una masa.
3. **Sí / no.** Sí = existe un acoplo de cuerda para el que, con los extra a la masa máxima que les toca, las tres fuerzas medidas llegan sin divergir a la
   escala de la cuerda con el acoplo común (niveles 2, 2, 10/3; desajuste ≤ 0,5 en 1/α, el umbral de siempre) y la Λ que usa es la de ese mismo acoplo. No = no
   existe para ningún acoplo con α ≤ 1. Correcciones de umbral: si no están calculadas, se da el tamaño que harían falta.
4. **Lectura conjugada.** ¿Cambia el conjunto de escalares neutros o las reglas? Si no cambia, la lista es la misma, y se comprueba con código. Otras
   lecturas con niveles (2, 2, 10/3), solo si el mismo programa las admite en menos de una hora.
5. **Top de F1 o F3.** Sí = conjunto de campos con F = 0 por reglas, D = 0, grupo del Modelo Estándar y el término permitido. No = la lista finita no lo tiene.
   Una respuesta «no» vale solo para «F = 0 por reglas»: no dice nada de cancelaciones entre coeficientes.
6. Cada respuesta es un orden de preferencia para este modelo, no una sentencia. Sin sorteos. Tres horas, un proceso.
