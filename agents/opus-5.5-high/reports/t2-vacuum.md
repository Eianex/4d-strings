# t2-vacuum: ¿tiene T2 un vacío que resista a todo orden, y qué sale de él?

Tarea `t2-vacuum`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8050 a R8059 (solo propuestas). Sin PR.
T1 y T2 = R1 y R2 de `t0-top.md`: rígidos Z6-II de A3⁸ #8 con T = 0 (sin U(1) anómala), k_Y = 8/3 y 11/3. En curso.

## Criterios, fijados antes de calcular (26 de diciembre)

Leído antes: `RULES.md`, `t0-top.md`, `su3-7-vacuum.md`, `su3-7-nine.md`, `coefficient-rule.md`, los programas `t0_top_*` y las reglas de `rigid_census_vacua.py`. Nada ejecutado.

1. **Segundo código.** Escrito desde el código de pegado de A3⁸, sin importar `strings4d`. Tiene que dar la misma lista de fermiones izquierdos (carga, sector, momento H, momento derecho), T = 0, anomalías cero
   (gauge, mixtas y gravitatoria), tres familias netas y las tres ternas del top con la suma de los tres momentos nula. Si no coincide, es lo primero del informe.
2. **Coeficiente cúbico.** Si los tres campos son exponenciales puras en el marco donde el giro es un desplazamiento y el momento total es cero, el correlador es una fase: |coeficiente| = 1 exacto. Se comprueba que cada carga tiene un solo vértice.
   La relación con g se fija con la reducción de super Yang-Mills (campo canónico, componente de raíz), no de memoria. y_t se da como múltiplo de g y luego el número con los datos de las fuerzas; se dice el factor de mezcla del Higgs si lo hay.
3. **F = 0 a todo orden.** Regla entera: carga de 22 componentes, sector mod 6, momento H (k_i ≥ 0 cambios de cuadro en cada plano) y momento derecho (suma de k_i raíces permitidas). Un término está prohibido solo con certificado exacto
   (carácter o programa entero sin solución). Respuestas posibles: *protegido a todo orden*; *genérico* (cuenta F menos relaciones contra direcciones D-planas, y solución de las primeras ecuaciones con lo que se pide de los coeficientes);
   *aislado* (tantas ecuaciones como incógnitas: sin decidir); *roto* (qué término y a qué grado). Una búsqueda acotada que no encuentra se dice así.
   D = 0 cuenta con todos los generadores, también los ocultos no abelianos y los que llevan hipercarga. Un punto numérico solo cuenta con V < 1e-50.
4. **Masas por estructura.** Por clases de la simetría discreta que queda: mínimo garantizado sin masa, máximo permitido y grado más bajo de cada término. «Permitido» nunca se escribe como «con masa». Goldstones fuera.
5. **Higgs.** El top cuenta solo si el H_u de la terna puede quedar ligero: garantizado (protegido), posible sin condiciones, o con n condiciones elegidas.
6. **Fuerzas a un lazo**, k = (11/3, 1, 1), M_cuerda ligada a g: (a) solo el contenido mínimo sin masa, compañeros a 1 y 10 TeV; (b) con masas solo si están determinadas; (c) qué contenido extra entre medias haría falta, como pregunta de aritmética.
   Se da el fallo en 1/α sin ajustar nada. Umbral de siempre: ≤ 0,5. Un ajuste con masas libres no cuenta como acierto.
7. **Trece comprobaciones** en tres columnas: garantizado / posible / prohibido, con los datos elegidos y los reproducidos.
8. Solo el experimento y la consistencia matemática excluyen. Sin sorteos de coeficientes para buscar; si hace falta un ejemplo, uno, dicho como tal. T1 después de T2 con los mismos criterios. Seis horas, un proceso.
