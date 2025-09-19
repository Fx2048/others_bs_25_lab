import random
# https://colab.research.google.com/drive/1uVRpUOdaUhmKGE6CibV9o8gt5gTKp0lu?usp=sharing

def generar_complemento(base):
    """Complemento de una base de ADN"""
    complementos = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return complementos.get(base, 'N')  # N por si no está

def generar_cadena_horquilla(M):
    """
    Genera una cadena de ADN de longitud M >= 40:
    - 1-10: tallo original
    - 11-20: bucle
    - 21-30: tallo complementario invertido
    - 31..M: cola extra (aleatoria)
    """
    if M < 40:
        raise ValueError("Para formar esta horquilla válida, M debe ser al menos 40")

    bases = ['A', 'G', 'T', 'C']
    cadena = [''] * M

    # 1) Tallo 1 (0..9)
    for i in range(10):
        cadena[i] = random.choice(bases)

    # 2) Bucle (10..19)
    for i in range(10, 20):
        cadena[i] = random.choice(bases)

    # 3) Tallo complementario (20..29) = complemento invertido de 0..9
    for i in range(20, 30):
        pos_comp = 29 - i  # 9,8,...,0
        cadena[i] = generar_complemento(cadena[pos_comp])

    # 4) Cola extra (30..M-1) – aleatoria
    for i in range(30, M):
        cadena[i] = random.choice(bases)

    return ''.join(cadena)

# Parámetros ΔG°37 simplificados
deltaG37 = {
    'AA': -1.00, 'TT': -1.00,
    'AT': -0.88, 'TA': -0.58,
    'CA': -1.45, 'TG': -1.45,
    'GT': -1.44, 'AC': -1.44,
    'CT': -1.28, 'AG': -1.28,
    'GA': -1.30, 'TC': -1.30,
    'CG': -2.17, 'GC': -2.24,
    'GG': -1.84, 'CC': -1.84
}

def calcular_energia_gibbs_horquilla(cadena):
    """
    Calcula energía ΔG°37 estimada del tallo apareado (1-10 con 21-30).
    No incluye penalización de bucle ni cola extra.
    """
    energia = 0.0
    # hebra 5' (bases 1-10)
    tallo1 = cadena[:10]
    # hebra 3' (bases 21-30), invertida para que quede en la misma orientación
    tallo2 = cadena[20:30][::-1]

    # Recorremos pares adyacentes de bases (nearest neighbor)
    for i in range(len(tallo1)-1):
        # dinucleótido en la hebra izquierda
        dinuc1 = tallo1[i:i+2]
        # dinucleótido complementario en la hebra derecha
        dinuc2 = tallo2[i:i+2]
        # de momento sumamos las energías de la hebra 5'
        energia += deltaG37.get(dinuc1, 0.0)
    return energia


def mostrar_estructura(cadena):
    tallo1 = cadena[:10]
    bucle  = cadena[10:20]
    tallo2 = cadena[20:30]
    cola   = cadena[30:]

    print(f"Estructura de horquilla:")
    print(f"5'-{tallo1}-{bucle}-{tallo2}-{cola}-3'")
    print(f"   {tallo1}")
    print(f"   {'|'*10}  (emparejamiento)")
    print(f"   {tallo2[::-1]}  (complementario)")
    print(f"   Cola extra: {cola}")
    print()

def main():
    try:
        N = int(input("Ingrese el número de cadenas a generar (N): "))
        M = int(input("Ingrese la longitud de cada cadena (M >= 40): "))

        if N <= 0:
            print("Error: N debe ser positivo")
            return

        if M < 40:
            print("Error: Para formar horquillas válidas, M debe ser al menos 40")
            return

        for i in range(N):
            cadena = generar_cadena_horquilla(M)
            energia = calcular_energia_gibbs_horquilla(cadena)
            print(f"\n--- CADENA {i+1} ---")
            print(f"Secuencia: {cadena}  (longitud {len(cadena)})")
            mostrar_estructura(cadena)
            print(f"Energía Libre de Gibbs (estimada para todo el tallo): {energia:.2f} kcal/mol")
            tallo_pares = [f"{cadena[j]}-{cadena[29-j]}" for j in range(10)]
            print("Emparejamientos del tallo:", ', '.join(tallo_pares))
            print("-"*60)

    except ValueError:
        print("Error: por favor ingresa números enteros válidos")

if __name__ == "__main__":
    main()
