import pandas as pd
import numpy as np
from sklearn.model_selection import cross_val_score, StratifiedKFold
from sklearn.preprocessing import QuantileTransformer
from sklearn.decomposition import PCA
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.feature_selection import SelectKBest, f_classif, mutual_info_classif, RFE, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_curve, auc
import matplotlib.pyplot as plt
import xgboost as xgb
import warnings
warnings.filterwarnings('ignore')

class miRNAClassifierPCAVariance:
    def __init__(self, excel_path=None, random_seed=222, variance_threshold=0.95):
        if excel_path is None:
            import os
            current_dir = os.path.dirname(os.path.abspath(__file__))
            parent_dir = os.path.dirname(current_dir)
            self.excel_path = os.path.join(parent_dir, 'data', 'pruned_preprocessed_data.xlsx')
        else:
            self.excel_path = excel_path
        self.random_seed = random_seed
        self.variance_threshold = variance_threshold
        self.biomarker_scores = {}
        
    def load_data(self):
        df = pd.read_excel(self.excel_path, header=None)
        y = df.iloc[0, 1:].values.astype(int)
        feature_names = df.iloc[1:, 0].values
        X_data = df.iloc[1:, 1:].values.astype(float)
        X = pd.DataFrame(X_data.T, columns=feature_names)
        X = X.replace([np.inf, -np.inf], np.nan).fillna(X.median())
        return X, y
        
    def select_30_biomarkers(self, X, y):
        f_scores, _ = f_classif(X, y)
        f_scores = np.nan_to_num(f_scores, 0)
        
        mi_scores = mutual_info_classif(X, y, random_state=self.random_seed)
        
        rf = RandomForestClassifier(n_estimators=100, random_state=self.random_seed, n_jobs=-1)
        rf.fit(X, y)
        rf_scores = rf.feature_importances_
        
        et = ExtraTreesClassifier(n_estimators=100, random_state=self.random_seed, n_jobs=-1)
        et.fit(X, y)
        et_scores = et.feature_importances_
        
        xgb_model = xgb.XGBClassifier(random_state=self.random_seed, eval_metric='logloss', verbosity=0)
        xgb_model.fit(X, y)
        xgb_scores = xgb_model.feature_importances_
        
        lr = LogisticRegression(random_state=self.random_seed, max_iter=1000)
        lr.fit(StandardScaler().fit_transform(X), y)
        lr_scores = np.abs(lr.coef_[0])
        
        rfe = RFE(RandomForestClassifier(n_estimators=50, random_state=self.random_seed), n_features_to_select=30)
        rfe.fit(X, y)
        rfe_scores = 1.0 / rfe.ranking_
        
        X_positive = X - X.min() + 1e-8
        chi2_selector = SelectKBest(chi2, k='all')
        chi2_selector.fit(X_positive, y)
        chi2_scores = chi2_selector.scores_
        chi2_scores = np.nan_to_num(chi2_scores, 0)
        
        def normalize(scores):
            scores = np.array(scores)
            return (scores - scores.min()) / (scores.max() - scores.min()) if scores.max() > scores.min() else np.ones_like(scores)
        
        composite_scores = (
            0.15 * normalize(f_scores) + 0.15 * normalize(mi_scores) + 0.10 * normalize(chi2_scores) +
            0.15 * normalize(rf_scores) + 0.15 * normalize(et_scores) + 0.10 * normalize(xgb_scores) +
            0.10 * normalize(lr_scores) + 0.10 * normalize(rfe_scores)
        )
        
        top_indices = np.argsort(composite_scores)[::-1][:30]
        selected_biomarkers = X.columns[top_indices].tolist()
        
        for i, biomarker in enumerate(selected_biomarkers):
            idx = X.columns.get_loc(biomarker)
            self.biomarker_scores[biomarker] = composite_scores[idx]
        
        return selected_biomarkers
        
    def create_pipeline_with_variance_pca(self, X_selected):
        preprocessor = QuantileTransformer(output_distribution='normal', random_state=self.random_seed)
        X_preprocessed = preprocessor.fit_transform(X_selected)
        
        pca = PCA(n_components=self.variance_threshold, random_state=self.random_seed)
        X_pca = pca.fit_transform(X_preprocessed)
        
        return X_pca, preprocessor, pca
        
    def plot_cv_roc_curves(self, X_processed, y, model):
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        
        plt.figure(figsize=(10, 8))
        
        fold = 1
        aucs = []
        
        for train_idx, test_idx in cv.split(X_processed, y):
            X_train, X_test = X_processed[train_idx], X_processed[test_idx]
            y_train, y_test = y[train_idx], y[test_idx]
            
            fold_model = ExtraTreesClassifier(
                n_estimators=200, max_depth=None, min_samples_split=2,
                min_samples_leaf=1, bootstrap=False, random_state=self.random_seed, n_jobs=-1
            )
            fold_model.fit(X_train, y_train)
            y_pred_proba = fold_model.predict_proba(X_test)[:, 1]
            
            fpr, tpr, _ = roc_curve(y_test, y_pred_proba)
            roc_auc = auc(fpr, tpr)
            aucs.append(roc_auc)
            
            plt.plot(fpr, tpr, linewidth=2, alpha=0.8, label=f'Fold {fold} (AUC = {roc_auc:.3f})')
            fold += 1
        
        plt.plot([0, 1], [0, 1], linestyle='--', alpha=0.8, color='gray')
        plt.xlim([0.0, 1.0])
        plt.ylim([0.0, 1.05])
        plt.xlabel('False Positive Rate')
        plt.ylabel('True Positive Rate')
        plt.title('Cross-Validation ROC Curves')
        plt.legend(loc="lower right")
        plt.grid(True, alpha=0.3)
        plt.tight_layout()
        
        import os
        current_dir = os.path.dirname(os.path.abspath(__file__))
        parent_dir = os.path.dirname(current_dir)
        data_dir = os.path.join(parent_dir, 'data')
        png_path = os.path.join(data_dir, 'miRNA_CV_ROC.png')
        plt.savefig(png_path, dpi=300, bbox_inches='tight')
        plt.show()
        
        return aucs
        
    def create_model(self):
        return ExtraTreesClassifier(
            n_estimators=200,
            max_depth=None,
            min_samples_split=2,
            min_samples_leaf=1,
            bootstrap=False,
            random_state=self.random_seed,
            n_jobs=-1
        )
        
    def run_analysis(self):
        X, y = self.load_data()
        selected_biomarkers = self.select_30_biomarkers(X, y)
        X_selected = X[selected_biomarkers]
        X_processed, preprocessor, pca = self.create_pipeline_with_variance_pca(X_selected)
        
        model = self.create_model()
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
        scores = cross_val_score(model, X_processed, y, cv=cv, scoring='roc_auc', n_jobs=-1)
        
        fold_aucs = self.plot_cv_roc_curves(X_processed, y, model)
        
        print(f"Mean AUC: {scores.mean():.4f}")
        print(f"Max AUC: {scores.max():.4f}")
        
        self.print_top_biomarkers()
        
        return {
            'biomarkers': selected_biomarkers,
            'mean_auc': scores.mean(),
            'max_auc': scores.max(),
            'scores': scores,
            'model': model
        }
        
    def print_top_biomarkers(self):
        sorted_biomarkers = sorted(self.biomarker_scores.items(), key=lambda x: x[1], reverse=True)
        
        print("\nTop 30 Biomarkers:")
        for i, (biomarker, score) in enumerate(sorted_biomarkers, 1):
            print(f"{i:2d}. {biomarker}")
        
        return [bio[0] for bio in sorted_biomarkers]

def main():
    classifier = miRNAClassifierPCAVariance(variance_threshold=0.95)
    results = classifier.run_analysis()
    return results

if __name__ == "__main__":
    results = main()