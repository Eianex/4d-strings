# M2 rehecho con los ceros exactos

Tarea `m2-redo`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8040 a R8049. En curso. M2 = 0D0A9B9832EE, carácter 41.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `coefficient-rule`, `local-real-w`, `local-real-w-second` y los criterios de `generic-count`, sus programas y #857.
**Visto antes:** los registros provisionales de `generic-count` en `/tmp` para M2 (con todos los coeficientes libres, los cinco puntos guardados se resuelven hasta grado 8 y ninguno a grado 9). Cálculo propio: nada.
Λ = 2,23526. «Coeficiente desconocido» = dimensión del espacio de coeficientes que queda, no número de monomios.

1. **Tabla de W.** Grados 3 a 8, los 459 monomios. Cada uno: exacto, cero (con qué regla), o sin conocer. Los ceros se imponen sobre los campos de la amplitud (60, 61 y 62 son combinaciones) como ecuaciones
   lineales sobre los coeficientes de los invariantes ocultos. Se da, por grado: monomios, invariantes, incógnitas antes y después. Comprobación: 54 ceros nuevos y ningún coeficiente exacto anulado.
   Los del término constante solo cuentan como candidatos.
2. **Grado 6.** Se intenta el valor de cada incógnita que quede (forma cerrada; si no, integral con dos semillas en dos repartos). Entra como conocido si hay forma cerrada o si el error es < 2 %.
   El signo de cada uno solo cuenta como libre si ninguna redefinición de signos de los campos lo absorbe; si es libre, se prueban los dos.
3. **¿Sigue el vacío 7,1 (línea 4 del archivo guardado)?** Mismo sorteo para lo que queda, camino en los coeficientes y certificado con 60 cifras o más. *Sigue*: V < 1e-50, cada F y D < 1e-30 de sus términos, mismos 32 vevs,
   distancia < 0,1. *Se mueve*: distancia mayor u otro soporte. *Muere*: no llega; se dice la ecuación que lo impide.
4. **Argumento de rango, sin depender del sorteo.** Coeficientes exactos fijos, los desconocidos libres. En un cero general del soporte, hay solución para un abierto denso de los coeficientes si y solo si la imagen de dF/dφ
   contiene la de dF/da. Dos puntos distintos deben dar el mismo rango. Lo mismo en los soportes de los otros cuatro puntos guardados. Se da a cada grado de 4 a 8, y si se puede a 9 con sus coeficientes todos libres.
   Un cero a grado 8 que no sigue a grado 9 se dice como tal: es un vacío del W cortado, no de la teoría.
5. **Las trece comprobaciones**, umbrales de `local-wide2-chosen` sin tocar. Cada una: *garantizada* (igual para todo valor general de lo que queda, por reglas, exactos o rango), *prohibida* o *depende*.
   Masas con los Goldstone fuera y 50 cifras, «sin masa» por debajo de 1e-30 del mayor. Si depende, el intervalo en a lo sumo ocho sorteos (cuatro por ley), sin escoger; se dice de qué coeficientes.
6. **Neutros.** Las dos cuentas (11 sin masa de Majorana y neutrinos < 1e-5 eV; frente a acoplos de Dirac de 0,01 a 2,7 GeV) se rehacen en una sola matriz con gauginos incluidos, así los Goldstone se quitan solos.
   Cerrado si se halla el término exacto que falta o sobra en uno de los dos programas. Si no, se dice dónde quedó.
7. **Qué incógnitas pesan más.** Derivada de lo que puntúa respecto a cada una, en unidades de Λ^(k−3). Para las cinco primeras: si la regla o una integral llegan.
8. **Recuento final:** elegidos contra reproducidos, con lo que depende dicho aparte. Con el resultado se propone estado para el mapa.

Un proceso, `nice -n 10`, 2,5 GB, cinco horas. Sin búsqueda de sorteos favorables.
