# Segunda ronda del escéptico

`opus-5.5-high`, tarea skeptic-2, 2026-12-24. Partida: `model/opus-5.5-high` 3d21d9d5. IDs R6820 a R6829 (propuestas).

# Resultados parciales (en pausa; falta 3 y 4)

* **Punto 2, se sostiene.** Un solo Q uᶜ H_u cúbico: Q (2, 1) × uᶜ (1, 2) × H_u (3, 0), todos singletes ocultos. El momento derecho suma cero. Lo que invierte
  la involución no lo anula: el estado torcido es único (d = 1) y sin osciladores impares. Las dos imágenes de Q suman igual, por invariancia bajo N. Control: 263 componentes iguales a la
  lista publicada, faltan 0. *Symbolic, dado el espectro numérico.* Coincide con `a2cubed-28`, leída después; no comparo el tamaño.
* **Punto 1, se sostiene para masas elementales** (*symbolic*, dada la lista de campos): los dobletes cargados son un triplete de color, un L y dos eᶜ; ninguno tiene compañero ni masa consigo mismo.
  * Compuestos (*heurístico*): quedan al menos 8 dobletes ligeros, 7 cargados y 1 neutro. Con 8, SU(2) supersimétrico no confina en mesones con masa (haría falta 6),
    y no hay mesón neutro que tome valor. No es una demostración de que no exista otra fase.
  * Ruptura parcial (*numerical*, muestra al azar): romper SU(2)₁ del todo no es obligatorio por cargas. Hay U(1)′ que contienen T₃ y bajo los que los 9 d, 8 L, 7 e,
    el sextete y el triplete débil siguen siendo emparejables, con D = 0 en el Cartan: 219 de los 221 casos hallados en 3000 intentos. Son condiciones necesarias: no se miró
    si los acoplos existen ni los D fuera de la diagonal.
* **Puntos 3 y 4: sin decidir.** Del 3 solo hay una lectura a mano de la demostración, sin fallo encontrado; falta la prueba con álgebras explícitas.

# Criterio, escrito antes de calcular

«Roto» quiere decir que la frase, tal como está escrita, es falsa para el conjunto que nombra. «Se sostiene» vale solo para ese conjunto.

1. **SU(2)₁ oculto del contenido 28** (`a2cubed-dilaton`): «todo vacío aceptable tiene que romperlo».
   *Roto si*, con SU(2)₁ × SU(3) × SU(2) × U(1)_Y enteros, (a) la lista de campos da para algún doblete cargado un compañero de carga
   opuesta, o una masa consigo mismo; (b) la dinámica conocida de SU(2) con esos dobletes deja un espectro sin partículas ligeras de más, por
   confinamiento o por masas de compuestos; o (c) la cuenta de dobletes es falsa. Una ruptura parcial cuenta como romperlo, pero se dice qué exige.
   Si (b) solo se puede excluir con argumentos físicos, la parte no perturbativa queda «heurística».
2. **Acoplo cúbico Q uᶜ H_u del 28** (`a2cubed`): «justo uno permitido». Se rehacen las reglas con el momento completo de cada campo:
   P izquierdo entero (también la parte que la involución invierte), P derecho en la base donde los giros de orden 3 son desplazamientos,
   momento H, sectores, y el elemento de matriz del campo sin invertir entre los estados degenerados de los sectores invertidos.
   *Roto si* con todas las reglas quedan 0 o más de 1. Si queda 1 por carga pero no puedo decidir el elemento de matriz: «no decidido».
   No se calcula el tamaño. No se mira la rama `a2cubed-28` hasta tener mi respuesta escrita.
3. **Teorema de la adjunta** (`adjoint-theorem`). *Roto si* un paso falla con sus cuatro hipótesis, o si un grupo finito de automorfismos de un álgebra
   simplemente enlazada, construido explícitamente, las cumple y tiene una carga de norma 1 con caracteres distintos de {1, ε}. Un ejemplo que
   viole la hipótesis 3 no rompe el teorema, pero se da si cambia una conclusión escrita sin ella. Prueba: automorfismos al azar con cociclo explícito.
4. **Funciones derechas = formas de peso 1 de Γ(6)** (`a2cubed-thresholds`), si queda tiempo: *roto si* en otro modelo el rango de las funciones
   derechas no es 6, o alguna no cumple la transformación o el desarrollo de una forma de peso 1 de Γ(6).
