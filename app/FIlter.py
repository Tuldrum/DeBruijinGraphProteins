import re
import statistics

import numpy as np


def prefix_repetitions_distribution(sequence, k):
    repetitions = {}
    pattern = rf"(?=(([a-zA-Z]{{{k}}}).*))"
    matches = re.finditer(pattern, sequence)

    for match in matches:
        prefix = match.group(2)
        repetitions.setdefault(prefix, []).append(match.start())

    results = {}
    for prefix, positions in repetitions.items():
        if len(positions) < 2:
            continue
        distances = [
            (positions[i + 1] - 1) - (positions[i] + (k - 1)) for i in range(len(positions) - 1)
        ]
        distancia_mas_frecuente = max(distances, key=distances.count)
        std_dev = statistics.stdev(distances) if len(distances) > 1 else 0
        mad = np.median(np.abs(distances - np.median(distances))) if len(distances) > 1 else 0
        results[prefix] = {
            "distancia_mas_frecuente": distancia_mas_frecuente,
            "std_dev": std_dev,
            "mad": mad,
            "num_repetitions": len(positions),
        }

    return results


if __name__ == "__main__":
    cadena = "LSFESKLNQGNKDILSLNEMNESELFLSFNDFYVYPSKFFLLSKKCKKIILLFLPKNVQSYEERLFL"
    k = 2
    resultado = prefix_repetitions_distribution(cadena, k)
    for prefix, info in resultado.items():
        print(
            f"Prefijo: {prefix}, "
            f"distancia_mas_frecuente: {info['distancia_mas_frecuente']}, "
            f"Desviación estándar: {info['std_dev']}, "
            f"MAD: {info['mad']}, "
            f"Cantidad de repeticiones: {info['num_repetitions']}"
        )
