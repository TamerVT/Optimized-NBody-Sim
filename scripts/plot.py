import pandas as pd
import matplotlib.pyplot as plt

# Data for average cycles by implementation and body count
data = {
    'base': [219.08e6, 2.29e9, 5.76e9, 18.60e9, 45.05e9],
    'v1':   [171.57e6, 1.87e9, 4.61e9, 14.88e9, 35.28e9],
    'v2':   [33.60e6, 359.05e6, 920.45e6, 2.95e9, 7.00e9],
    'v3':   [31.96e6, 364.40e6, 908.52e6, 2.95e9, 7.02e9],
    'v4':   [33.18e6, 355.65e6, 891.62e6, 2.89e9, 6.80e9],
    'v5':   [31.05e6, 357.62e6, 891.09e6, 2.83e9, 6.80e9],
    'v6':   [16.20e6, 204.14e6, 525.92e6, 1.71e9, 4.02e9]
}

body_counts = [1000, 5000, 10000, 25000, 50000]

df = pd.DataFrame(data, index=body_counts)

# Plotting
plt.figure(figsize=(10, 6))
for implementation in df.columns:
    plt.plot(df.index, df[implementation], marker='o', label=implementation)

plt.xlabel('Number of Bodies')
plt.ylabel('Average Cycles')
plt.title('Average Cycles by Implementation')
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()
