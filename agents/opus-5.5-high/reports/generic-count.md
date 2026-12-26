# Cuenta sin coeficientes de los mejores modelos

Tarea `generic-count`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8030 a R8039. En curso.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, `su3-7-nine.md`, `local-real-w.md`, `local-real-w-second.md`, `local-allorders-scan.md`, sus programas y #857. Nada ejecutado.
Modelos, por orden: M2 (0D0A9B9832EE), M10 (ADE85C047396:0:1), M9 (A2875013B181:0:2), M1 (551D40AD725A), M4 (C14C91A0588D), M8 (28:666).

1. **Cuenta a todo orden.** Las reglas de selección se escriben como cargas (continuas y discretas); W tiene la carga t. S es un conjunto de campos neutros con todos sus vevs encendidos, posible con D = 0.
   Si t está en el retículo de S, W se enciende a algún grado y las ecuaciones igualan a las incógnitas (puntos aislados): *sin decidir* con vevs de orden uno. Si t no está, W = 0 en S a todo grado y solo cuentan
   las ecuaciones de los campos de carga t menos las cargas de S, menos las relaciones gauge. Exceso = direcciones D-planas − ecuaciones. *Vacío genérico* si exceso ≥ 0 y el jacobiano genérico tiene rango completo.
2. **Cuenta a grado N** (para los puntos conocidos, donde t está en el retículo). Con los invariantes ocultos I_k y coeficientes a_k libres, F = 0 es lineal en a. En un φ al azar del soporte y un a al azar que cumpla F = 0:
   hay solución para un conjunto abierto denso de coeficientes si y solo si la imagen de dF/dφ contiene la de dF/da. No es un sorteo: el resultado del rango es el mismo salvo en un conjunto de medida cero (dos semillas para comprobarlo).
   Cúbicos y cuárticos exactos donde existan. Se da el número de direcciones planas a cada N y el primer N en que falla.
3. **Masas.** Por clases de la simetría que queda, quitando los Goldstone: parejas sin masa a todo grado; y rango genérico y primer grado de las demás.
4. **Higgs.** *Protegido*: un par sin masa a todo grado. *Ajustado*: hace falta una condición sobre las direcciones planas (se dice cuántas quedan). *Pesado*: ni eso. Top: acoplo permitido entre ese H_u y un Q y un u que quedan ligeros, con su grado.
5. **Soportes.** El conocido de cada modelo, y todos los conjuntos S de simetría de orden 2 y 3 con t fuera del retículo, exactamente el grupo del Modelo Estándar y exceso ≥ 0. Si la lista completa no cabe en tiempo, se dice qué parte se vio.
6. **Tabla de trece** (grupo; familias; Higgs ligero; dos de fuerzas; protón 5 y 6; extras; top; tres up; bottom; tau; neutrinos): garantizado / posible / prohibido. «Posible» no es «sale».
7. Un modelo pasa si un mismo S da vacío, todas las parejas extra con masa, Higgs ligero y top. Un fallo es de ese S, no del modelo, salvo lista completa.
8. **Dónde puede fallar:** relaciones entre coeficientes, ceros que las reglas no ven (`coefficient-rule`), vevs de orden uno, términos no perturbativos.
9. Control: el programa debe repetir la tabla de `su3-7-nine` (+2, +3, …) o una parte independiente de ella. Cinco horas, un proceso.
