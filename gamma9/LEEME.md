# Guía breve de la comprobación

El segundo coeficiente de Cₖ es el que multiplica a nᵏ en la contribución conexa de k reinas etiquetadas. Al pasar al número de posiciones de q reinas indistinguibles, se combinan componentes de varios tamaños y se eliminan las etiquetas. Por eso c(9,1) y γ₉(9;n) son cantidades distintas.

## Cómo consultar γ₉

Abre un terminal en esta carpeta. Python 3.10 o posterior basta. Los argumentos son el número de reinas y el lado del tablero, en ese orden.

    python3 consulta.py 9 9

Se obtiene la fracción −1315792518880655559691/237644668800000. Es el coeficiente de n⁹ en la clase n ≡ 9 (mod 60) para nueve reinas. El conteo completo incluye otras potencias de n.

También se puede usar directamente la tabla ampliada en [assembly/theta9.tsv](assembly/theta9.tsv). Elige la fila r = n mod 60. Para cada columna m desde 5 hasta el menor de q y 18, divide su valor por el factorial de q−m y suma. Para q = 9, los divisores de las columnas m5 a m9 son 24, 6, 2, 1 y 1. Las tablas contienen fracciones exactas. Si las abres en una hoja de cálculo importa las columnas como texto para evitar conversiones automáticas en fechas.

## Qué revisar primero

1. **El peso de las coincidencias**, página 3 del PDF. Con dos reinas en una casilla coinciden cuatro proyecciones. Al elegir solo dos hay seis posibilidades. Tras sumar también las selecciones de tres y de cuatro queda 6−4+1 = 3. La prueba general justifica que el factor 1/2 se conserva cuando hay ramas unidas a las dos reinas.
2. **La paridad de las diagonales**, página 5. Una pareja de diagonales puede cruzarse entre casillas. La fórmula mantiene la paridad de cada diagonal durante todo el ciclo.
3. **La combinación de bloques**, páginas 7 y 8. Para γ₉ se necesitan c(9,1), c(10,0) y, en el producto de tamaños 9 y 2, c(9,0). El resto se recupera de las funciones generatrices para un máximo de ocho reinas.

La ejecución completa se reproduce con el comando siguiente. La opción de cuatro procesos puede omitirse.

    python3 reproduce.py --full --workers 4

Para comprobar por separado el término más delicado, ejecuta la prueba escalar. La última fila debe ser 9 seguida de −283875454068.

    python3 audit/pair.py

Las dos implementaciones comparten la reducción matemática. El cotejo con las funciones de Parker llega hasta k = 8. El caso k = 9 sigue pendiente de revisión humana independiente. El historial de la ejecución está en [audit_full.txt](audit_full.txt) y el desglose por longitud de ciclo en [cycles.tsv](cycles.tsv).
