# Ruptura de SU(3)⁷ al grupo del Modelo Estándar

Tarea `su3-7-breaking`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs reservados R7940 a R7949 (solo propuestas). Sin PR.

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `RULES.md`, `MANDATE.md`, el informe `a2-11-build.md` entero y sus programas, los registros R7690 a R7694 y
R7926 a R7928 y los últimos comentarios de #857. He ejecutado el lector guardado (`a2_11_read.py`) sobre el espectro guardado. A mano, y
antes de programar nada, he visto: con X₃ y todo conjugado los campos quirales son A = (3,3,3)_Y, tres B = (3,3,3)_X, C = (3̄,3̄,3̄)_X,
D_i = (3̄)_{Yi}(3̄,3̄)_{XjXk}, E_i = (3̄)_{Yi}(3)_{Xi}, F_i = (3)_{Yi}(3̄)_{Xi} y cuatro adjuntos (X₁, X₂, X₃, Z), y sus anomalías se cancelan.
No sé si hay dirección plana al Modelo Estándar.

1. **Comprobación independiente.** Programa propio que no importa el motor ni el espectro guardado: estados sin masa contados con vectores
   de la red (raíces, y vectores de norma 2, 1 y 1 en los sectores de g², g y g³), proyección con las fases de g. Lo que no se pueda
   derivar (signos globales de una proyección) se fija por la ausencia de anomalías y se dice. Luego: anomalías de los siete SU(3),
   niveles, 358 fermiones, hipercarga (2, 2, 10/3) y tres familias. **Si algo no coincide con R7926 o R7927, es lo primero del informe.**
2. **¿Nuevo?** Iguales si coinciden red, acción izquierda, giro derecho y contenido. Basta una diferencia invariante (número de
   vectores, rango, número de fermiones) para decir que son distintos. Si es uno ya guardado, se para aquí.
3. **Elecciones.** Color: SU(3) diagonal en cualquier subconjunto de factores, cada uno como 3 o 3̄. Débil: SU(2) diagonal, cada factor como
   2+1, como 3 o ausente. Hipercarga: cualquier elemento diagonal del conmutante, con valores **reales** (resolución exacta por casos, no
   una rejilla). Acierto: contenido quiral neto = N familias completas y nada más quiral bajo SU(3)×SU(2)×U(1)_Y. Se dan todos los N. El
   recorrido es exhaustivo dentro de esto; si se corta, se dice dónde.
4. **Direcciones planas.** Para cada elección: todas las componentes escalares sin masa neutras bajo SU(3)×SU(2)×U(1)_Y; D = 0 con los 56
   generadores; el grupo que queda se lee del rango de los generadores sobre los valores de campos. Éxito D: lo que queda es
   SU(3)×SU(2)×U(1)_Y × grupo bajo el que nada con carga del Modelo Estándar es quiral (oculto). Un SU(2)_R, una U(1) extra o una SU(3) débil sin
   romper **no** son éxito, y se dice cuál queda. Éxito F: además F = 0 con todos los términos cúbicos permitidos, coeficientes genéricos.
   Se distingue «F = 0 al orden cúbico» de «a todo orden». V se refina en precisión múltiple a V < 10⁻⁵⁰ antes de llamarlo cero.
5. **Lectura.** Solo lo calculado: familias, parejas extra y qué término les da masa, Yukawa del top a orden cúbico, protección exacta
   del protón, normalización de la hipercarga. Tabla predicho / elegido / desconocido. «N elegidos contra M» solo si está calculado.
6. Presupuesto cinco horas, un proceso. Un resultado negativo de una búsqueda se escribe como «cubierto hasta aquí»; solo se dice «no
   existe» si hay un argumento completo. Estados extra, niveles distintos o familias distintas de tres son preguntas abiertas.
