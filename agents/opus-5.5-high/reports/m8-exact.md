# M8 (28:666): qué es exacto con la trialidad bariónica

`opus-5.5-high` (Opus 5.6), tarea m8-exact, empezada el 26 de diciembre de 2026. IDs propuestos R7990 a R7999. M8 = 28:666, entrada 129.

*(resultado: pendiente)*

# Criterios, escritos y subidos antes de calcular

**Entrada.** La entrada 129 de `det192_filters_embed.jsonl` y sus trialidades (R7849). No se buscan otros modelos ni otras redes.
**Coeficientes.** Ninguno se sortea para decidir un sí o un no. Cada afirmación lleva una de estas dos marcas: *para todo coeficiente* o *permitido por las reglas* (cota).

1. **Isometría W → −W.** Es g a la izquierda y −1 a la derecha. *Existe sobre los campos* si hay fases η(f) para los campos zurdos con: (a) cada campo va a uno
   con carga g(p), mismo sector y supermultiplete; (b) conmuta con todas las raíces (E_a → ε_a E_g(a)); (c) todo acoplo cúbico permitido va a uno permitido, y las
   fases son compatibles con W → −W (sistema lineal exacto módulo 1). Las θ² y θ³ con varios estados derechos se tratan con la acción explícita de −1 en los estados de giro, no solo
   ajustando a los cúbicos; si no se consigue, se dice cuántas soluciones no equivalentes quedan.
   - *Prohíbe μ* si ninguna combinación de la isometría con un carácter de las etiquetas y con la trialidad, conservada por un vev con D = 0 que deja el Modelo Estándar, permite H_uH_d con ningún número de vevs.
   - *Convive con la trialidad* si hay un punto D = 0 con todos los generadores, vevs invariantes bajo las dos y 12 generadores. Un no exige certificado (programa lineal) o se declara «no encontrado».
2. **F = 0.** N = singletes neutros bajo la trialidad. Solo cuentan las F de N (las demás son cero por la trialidad). Para un soporte S ⊂ N y cada campo i de N:
   - *obstruida* si la ecuación tiene un único término (salvo invariantes no abelianos, que se tratan aparte) hasta el grado mirado y su coeficiente no es cero exacto;
   - *automática a todo orden* si w − x_i no está en el semigrupo entero generado por S (programa entero, o un funcional lineal/carácter que lo certifique).
   Un soporte *vale a todo orden* si todas sus F son automáticas y tiene D = 0 con los 22 Cartan (condición necesaria) y después con todas las raíces. Se busca el mayor. Si no hay,
   se da el grado hasta el que un soporte con D = 0 no está obstruido, y el recuento ecuaciones contra incógnitas. Eso último es genérico (*heuristic*).
3. **Octete.** Masa de W: número mínimo de vevs (16 en R7850, se repite) y tamaño con vevs ≤ el del término de Fayet-Iliopoulos. Después de romper la supersimetría: primer
   término de K permitido (O O × vevs × vevs*), y mezcla con el gluino (O × vevs en la función cinética). La cota experimental se cita solo de documentos abiertos aquí. *Pasa* si la masa máxima
   queda por encima de la cota con m_S que no se elige para ello; si no, se da la m_S mínima.
4. **Yukawas y neutrinos.** Orden mínimo en vevs de cada entrada, con los soportes de 1 y 2. No se da ningún valor de masa como reproducido.
5. **Segundo código.** Corto, sin importar `det192_filters_*` ni `index_audit_*`: lee cargas y raíces, comprueba la trialidad en los campos, en todos los cúbicos permitidos y en las raíces, y D = 0 con el
   álgebra construida de otro modo. Vale si no hay violaciones y D² < 1e-24, y si un control (una fase cambiada) falla.

**Parada.** Cuatro respuestas y la comprobación. No se camina ningún vacío con coeficientes sorteados salvo, si acaso, un control acotado y marcado.
