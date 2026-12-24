# Coeficientes exactos de W por encima del orden cúbico, clase A₂³

Tarea `higher-couplings`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. En curso.

# Criterios, escritos antes de calcular

**1. Montaje.** La derecha está en el punto SU(3)³: los giros de orden 3 son desplazamientos, la única torsión que queda es la involución N (7 direcciones izquierdas y 2 derechas invertidas), con un solo punto fijo (d = 1).
Un campo es E (exponencial, sumada con su imagen por N) o T (campo de giro de orden 2 por exponencial). Hacen falta:
* correladores con 0 T: productos de potencias; con 2 T: productos de potencias en la cubierta doble z = w²; con 4 T: suma de red sobre un toro. El campo en imagen 0 sale de T_F, que aquí es suma de exponenciales;
* cociclos de la red covariante completa y el levantamiento de N. *Pasa* si la red generada es unimodular, si las fases de N son compatibles con todos los estados físicos E y T, y si el álgebra en el sector T tiene solución única.
Si algo de esto no cierra, se dice cuál y se para.

**2. Controles antes de afirmar nada.**
* (a) Los cúbicos salen iguales a los 217 publicados en módulo. La amplitud ψψ̄φφ̄ da el intercambio de vector con g de nivel 1 y el de un campo con el cuadrado del cúbico, con la misma constante K.
* (b) Límite de momento cero independiente de la dirección en (s, t). Si hay polo o dependencia, se resta el intercambio sin masa y se dice.
* (c) Términos permitidos por `a2cubed_rules.py` / `a2cubed_28_challenge_rules.py`: 563 monomios. Todo término prohibido da cero sin mirar la integral; cada permitido que dé cero se anota como hallazgo.
* (d) El resultado no cambia al elegir qué campo lleva la imagen 0 ni cuál se integra (tolerancia 1e-8 en las integrales de potencias, 1e-5 en las del toro).
* (e) Los monomios unidos por el grupo gauge siguen Clebsch–Gordan en módulo.
Un fallo de (a), (d) o (e) para el trabajo hasta entenderlo.

**3. Resultado.** Los 563 coeficientes del contenido 28, con W = g_st² √α′ λ φ₁φ₂φ₃φ₄, λ = I/2π. Distribución de |λ| por clases de multipletes: mediana, extremos, ceros, valores repetidos. «De orden uno» si al menos el 68 % cae entre 1/3 y 3.

**4. Consecuencia.** Comparar con los sorteos de módulo 0,5 a 1,5 y 0,5 a 2 en unidades de 1/√α′, y decir en qué factor cambian los términos de un vev. Coste de los órdenes 3 a 8 estimado con tiempos medidos.
