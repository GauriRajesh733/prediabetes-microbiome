"""
Utility functions for dimensionality reduction and data clustering.
"""
import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import matplotlib.pyplot as plt

def pca_via_svd(rclr_matrix):
    """Calculate PCA using SVD assuming data already mean centered."""
    U, S, V_T = np.linalg.svd(rclr_matrix, full_matrices=True)

    # eigenvalues represent variance along new principal components
    eigenvalues = S**2

    return V_T, eigenvalues

def project_data(rclr_matrix, V_T, n_components):
    """Project data onto first n principal components."""   
    return rclr_matrix @ V_T[:n_components, :].T


def find_best_clusters(rclr_matrix, V_T, n_components_list, k_range, random_state=1):
    """Evaluate K-Means clustering across different PCA dimensions and cluster counts using silhouette scores to identify best combination."""
    
    best_score = None
    best_n = None
    best_k = None
    best_labels = None

    # map (n,k) to silhouette score
    results = {}

    for n in n_components_list:
        X = project_data(rclr_matrix, V_T, n)

        for k in k_range: 
            kmeans = KMeans(n_clusters=k, random_state=random_state, n_init='auto')
            labels = kmeans.fit_predict(X)
            score = silhouette_score(X, labels)
            results[(n,k)] = score

            if not best_score or score > best_score:
                best_score = score
                best_n = n
                best_k = k
                best_labels = labels

    return best_score, best_n, best_k, best_labels, results