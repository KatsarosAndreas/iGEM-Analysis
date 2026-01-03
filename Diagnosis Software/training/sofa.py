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

data_path = os.path.join('..', 'data', 'human_miRNA_currents_uA_sepsis_SOFA.csv')
# Read completely raw to understand structure  
data_raw = pd.read_csv(data_path, header=None)

# First row has empty first cell, then SOFA scores (1-24) as class labels
sofa_scores = data_raw.iloc[0, 1:].values.astype(int)

# Set up the data with miRNA names as index, starting from row 1
data = data_raw.iloc[1:].copy()
data = data.set_index(data.iloc[:, 0])
data = data.iloc[:, 1:]  # Remove the index column from data

features_150 = data.loc['hsa-miR-150-5p'].values.astype(float)
features_486 = data.loc['hsa-miR-486-5p'].values.astype(float)

# Use SOFA scores directly as multi-class labels (1-24)
y = sofa_scores
X = np.column_stack([features_150, features_486])

print(f"SOFA score range: {np.min(sofa_scores)} - {np.max(sofa_scores)}")
print(f"Unique SOFA scores: {sorted(np.unique(sofa_scores))}")
print(f"Number of classes: {len(np.unique(sofa_scores))}")
print(f"Total samples: {len(y)}")

# Check class distribution
unique_classes, class_counts = np.unique(y, return_counts=True)
print("Class distribution:")
for cls, count in zip(unique_classes, class_counts):
    print(f"  SOFA {cls}: {count} samples")

if len(np.unique(y)) < 2:
    print("Error: Only one class present in the data. Cannot train classifier.")
    exit(1)

scaler = StandardScaler()
X_scaled = scaler.fit_transform(X)

param_grid = {
    'hidden_layer_sizes': [(100,), (200,), (100, 50), (200, 100)],
    'alpha': [0.0001, 0.001, 0.01],
    'learning_rate_init': [0.001, 0.01],
    'max_iter': [1000]  # Increased for multi-class
}

mlp = MLPClassifier(random_state=42)

# Use stratified K-fold but handle classes with very few samples
min_class_count = np.min(class_counts)
n_splits = min(5, min_class_count)
if n_splits < 2:
    print(f"Warning: Some classes have only {min_class_count} samples. Using n_splits=2")
    n_splits = 2

cv = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=42)

grid_search = GridSearchCV(
    mlp, 
    param_grid, 
    cv=cv, 
    scoring='f1_macro',  # Use macro F1 for multi-class
    n_jobs=-1
)

grid_search.fit(X_scaled, y)

best_model = grid_search.best_estimator_
best_score = grid_search.best_score_

print(f"Best macro F1 score: {best_score:.4f}")

model_config = {
    'hidden_layer_sizes': best_model.hidden_layer_sizes,
    'alpha': best_model.alpha,
    'learning_rate_init': best_model.learning_rate_init,
    'max_iter': best_model.max_iter,
    'random_state': best_model.random_state,
    'solver': best_model.solver,
    'activation': best_model.activation,
    'num_classes': len(unique_classes),
    'class_labels': unique_classes.tolist()
}

with open(os.path.join('..', 'data', 'sofa_model_config.json'), 'w') as f:
    json.dump(model_config, f, indent=2)

with open(os.path.join('..', 'data', 'sofa_model.pkl'), 'wb') as f:
    pickle.dump(best_model, f)

with open(os.path.join('..', 'data', 'sofa_scaler.pkl'), 'wb') as f:
    pickle.dump(scaler, f)