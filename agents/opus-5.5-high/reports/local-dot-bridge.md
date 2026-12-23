# Puente con dot: qué cambia para la línea Opus y si sus redes dan tres familias a nivel 2

Tarea `dot-bridge`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Parte de `origin/dot` d965ba89 (solo lectura).
Identificadores propuestos: R6340 a R6359.

## Criterio de aceptación (escrito y subido antes de calcular)

**Parte 1.** Cada punto de dot que se use como «comprobado» se rehace aquí con código o cuenta propia. Lo que no se
rehaga se marca como «leído, no comprobado».

**Parte 2.** Giro de orden 6 con polinomio (x−1)¹⁴(x+1)⁸(x²−x+1)²(x²+x+1).

1. Antes de nada nuevo: reproducir el testigo 0110/13 de dot (416 fermiones de Weyl, 56 vectores, sin taquiones, tres
   familias netas, niveles 1, k_Y = 17/3) con su script y con un segundo método sin funciones de partición.
2. Comparación de redes: determinante de la red fija I y raíces de cada red de dot, frente a las redes que barre
   `z6i-class`. Un invariante distinto basta para decir «otra red»; si coinciden todos, se dice «no decidido».
3. Conjunto de desplazamientos: todas las clases h ∈ I/6 módulo I* con ajuste de niveles, en las redes de dot 0110 y
   0011 (0101 es isométrica a 0011) y en la vecina de Golay de partida. Los otros doce caracteres se incluyen si no
   repiten red. Se reduce solo por automorfismos comprobados que conmutan con el giro. Si algo queda fuera, se dice.
4. Dos levantamientos del giro derecho: N = 1, (1/6, 1/6, −1/3), y el de dot sin supersimetría, (1/6, 1/3, 7/6).
5. **Positivo:** un modelo explícito con k₃ = k₂ = 2, k_Y = 10/3, un vector F en I con F² = 4 y F·h entero (cargas
   normales a toda masa), neto 3 (Q, uᶜ, dᶜ, L, eᶜ) y nada más, lista de extras, anomalías y Green-Schwarz exactos y
   espectro por dos métodos. En el caso sin supersimetría, además cero taquiones.
6. **Negativo:** ninguna clase del punto 3 cumple el índice, con el contador de índices contrastado con el motor
   modular en una muestra que incluya modelos con y sin candidatos. No se llama completo a nada que sea una muestra.
7. ¿Mejoran los no supersimétricos k_Y = 17/3? Mejorar es k_Y/k₂ menor con cargas normales a toda masa y tres familias.
