import pandas as pd
import numpy as np
from sklearn.neural_network import MLPClassifier
from sklearn.model_selection import GridSearchCV, StratifiedKFold
from sklearn.metrics import f1_score
from sklearn.preprocessing import StandardScaler
import pickle
import json
import warnings
import os

warnings.filterwarnings('ignore')

data_path = os.path.join('..', 'data', 'human_miRNA_currents_uA_gram_negative.csv')
# Read completely raw to understand structure  
data_raw = pd.read_csv(data_path, header=None)

# First row has empty first cell, then binary labels (0s and 1s)
y = data_raw.iloc[0, 1:].values.astype(int)

# Set up the data with miRNA names as index, starting from row 1
data = data_raw.iloc[1:].copy()
data = data.set_index(data.iloc[:, 0])
data = data.iloc[:, 1:]  # Remove the index column from data

# Extract features from specific miRNA rows
features_150 = data.loc['hsa-miR-150-5p'].values.astype(float)
features_486 = data.loc['hsa-miR-486-5p'].values.astype(float)

X = np.column_stack([features_150, features_486])

print(f"Class distribution: {np.bincount(y)}")
print(f"Total samples: {len(y)}")

if len(np.unique(y)) < 2:
    print("Error: Only one class present in the data. Cannot train classifier.")
    exit(1)

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

param_grid = {
    'hidden_layer_sizes': [(50,), (100,), (50, 25), (100, 50)],
    'alpha': [0.0001, 0.001, 0.01],
    'learning_rate_init': [0.001, 0.01],
    'max_iter': [500]
}

mlp = MLPClassifier(random_state=42)
cv = StratifiedKFold(n_splits=max(2, min(5, np.min(np.bincount(y)))), shuffle=True, random_state=42)

grid_search = GridSearchCV(
    mlp, 
    param_grid, 
    cv=cv, 
    scoring='f1', 
    n_jobs=-1
)

grid_search.fit(X_scaled, y)

best_model = grid_search.best_estimator_
best_score = grid_search.best_score_

print(f"Best F1 score: {best_score:.4f}")

model_config = {
    'hidden_layer_sizes': best_model.hidden_layer_sizes,
    'alpha': best_model.alpha,
    'learning_rate_init': best_model.learning_rate_init,
    'max_iter': best_model.max_iter,
    'random_state': best_model.random_state,
    'solver': best_model.solver,
    'activation': best_model.activation
}

with open(os.path.join('..', 'data', 'gram_model_config.json'), 'w') as f:
    json.dump(model_config, f, indent=2)

with open(os.path.join('..', 'data', 'gram_model.pkl'), 'wb') as f:
    pickle.dump(best_model, f)

with open(os.path.join('..', 'data', 'gram_scaler.pkl'), 'wb') as f:
    pickle.dump(scaler, f)