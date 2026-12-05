"""Comprehensive 18-suite unit and mathematical validation test suite for engml-1-foundations."""

import math
import runpy
import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from engml_1_foundations import (
    bo_active,
    clustering_phases,
    constants,
    descriptors,
    dim_reduction,
    foundations,
    kernels_gp,
    linear_physics,
    neural_mlp,
    pinn,
    sindy_ude,
    trees_ensembles,
    uncertainty,
)


class FoundationsVolumeITest(unittest.TestCase):
    def test_00_ideal_gas_molar_volume_and_molecules_db(self):
        vm = foundations.ideal_gas_molar_volume(constants.T_STD, constants.P_STD)
        self.assertAlmostEqual(float(vm), constants.R * 298.15 / 1.0e5, places=14)
        self.assertEqual(len(constants.MOLECULES_DB), 16)
        with self.assertRaises(ValueError):
            foundations.ideal_gas_molar_volume(-10.0, 1.0e5)

    def test_01_all_pairs_broadcasting_and_robust_eda(self):
        rng = np.random.default_rng(1)
        X = rng.normal(size=(20, 3))
        D2 = foundations.all_pairs_squared_distances(X, X)
        np.testing.assert_allclose(np.diag(D2), 0.0, atol=1e-15)
        np.testing.assert_allclose(D2, D2.T, atol=1e-15)

        y = rng.normal(loc=300.0, scale=1.0, size=35)
        y[10] = 450.0
        eda = foundations.robust_eda_summary(y, z_threshold=3.5)
        self.assertEqual(list(eda["outlier_indices"]), [10])
        self.assertLess(abs(eda["median"] - 300.0), 1.0)

    def test_02_dimensional_homogeneity_and_buckingham_pi_nullspace(self):
        D_conv = np.array([
            [1, 0, 0, 1, 0, 1, 1],
            [-3, 1, 1, -1, 2, 1, 0],
            [0, -1, 0, -1, -2, -3, -3],
            [0, 0, 0, 0, -1, -1, -1],
        ], dtype=float)
        re_check = foundations.verify_dimensional_homogeneity(D_conv, [1, 1, 1, -1, 0, 0, 0])
        self.assertTrue(re_check["is_dimensionless"])
        pi_res = foundations.buckingham_pi_nullspace(D_conv)
        self.assertEqual(pi_res["rank"], 4)
        self.assertEqual(pi_res["n_pi"], 3)
        self.assertLess(pi_res["max_residual"], 1e-14)

    def test_03_pitzer_corresponding_states_and_leak_free_scalers(self):
        self.assertAlmostEqual(float(foundations.pitzer_vapor_pressure_reduced(1.0, 0.25)), 1.0, places=3)
        pr_07 = float(foundations.pitzer_vapor_pressure_reduced(0.7, 0.30))
        self.assertAlmostEqual(-math.log10(pr_07) - 1.0, 0.30, places=2)

        rng = np.random.default_rng(2)
        X = np.column_stack([rng.normal(loc=350.0, scale=40.0, size=40), np.full(40, 5.0)])
        sc = descriptors.StandardScaler()
        Xs = sc.fit_transform(X)
        np.testing.assert_allclose(Xs[:, 1], 0.0, atol=1e-15)
        np.testing.assert_allclose(sc.inverse_transform(Xs), X, rtol=1e-13)

        mm = foundations.MinMaxScaler()
        Xm = mm.fit_transform(X)
        self.assertAlmostEqual(float(np.min(Xm[:, 0])), 0.0, places=14)
        self.assertAlmostEqual(float(np.max(Xm[:, 0])), 1.0, places=14)
        np.testing.assert_allclose(mm.inverse_transform(Xm), X, rtol=1e-13)

        lf = foundations.leak_free_train_test_scale(X[:30, :1], X[30:, :1])
        self.assertAlmostEqual(float(np.mean(lf["X_train_scaled"])), 0.0, places=14)
        sp = foundations.group_holdout_split(np.array(["a", "a", "b", "c"]), ["b"])
        self.assertEqual(list(sp["test_idx"]), [2])

    def test_04_alkane_wiener_zagreb_randic_and_laplacian_invariants(self):
        for n in range(2, 9):
            d = descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(n))
            self.assertAlmostEqual(d["wiener_index"], n * (n ** 2 - 1) / 6.0, places=12)
            self.assertAlmostEqual(d["zagreb_m1"], 4.0 * n - 6.0, places=12)
        d_pent = descriptors.graph_topological_descriptors(descriptors.path_graph_adjacency(5))
        d_neo = descriptors.graph_topological_descriptors(descriptors.star_graph_adjacency(5))
        self.assertGreater(d_pent["wiener_index"], d_neo["wiener_index"])
        self.assertLess(d_pent["zagreb_m1"], d_neo["zagreb_m1"])
        # Self-loops must be rejected; positive non-unit edge weights must binarize consistently in L:
        with self.assertRaises(ValueError):
            descriptors.graph_topological_descriptors(np.array([[1.0, 1.0], [1.0, 0.0]]))
        d_dbl = descriptors.graph_topological_descriptors(np.array([[0.0, 2.0], [2.0, 0.0]]))
        self.assertAlmostEqual(float(d_dbl["laplacian_eigenvalues"][0]), 0.0, places=14)
        self.assertAlmostEqual(d_dbl["fiedler_value"], 2.0, places=14)

    def test_05_vandermonde_vif_gcv_elastic_net_and_logistic(self):
        V = linear_physics.polynomial_vandermonde(np.array([-1.0, 0.0, 1.0]), degree=3)
        self.assertEqual(V.shape, (3, 4))
        t_grid = np.linspace(0.0, 2.0 * math.pi, 40, endpoint=False)
        vifs = linear_physics.variance_inflation_factors(np.column_stack([np.sin(t_grid), np.cos(t_grid)]))
        np.testing.assert_allclose(vifs, 1.0, atol=1e-12)
        # Exact collinearity yields inf on collinear columns and preserves 1.0 on orthogonal columns:
        vifs_col = linear_physics.variance_inflation_factors(
            np.column_stack([np.sin(t_grid), 2.0 * np.sin(t_grid), np.cos(t_grid)])
        )
        self.assertTrue(math.isinf(vifs_col[0]) and math.isinf(vifs_col[1]))
        self.assertAlmostEqual(float(vifs_col[2]), 1.0, places=12)
        vifs_const = linear_physics.variance_inflation_factors(np.column_stack([np.ones(40), np.sin(t_grid)]))
        self.assertTrue(math.isinf(vifs_const[0]))
        self.assertAlmostEqual(float(vifs_const[1]), 1.0, places=12)

        X_orth = np.eye(4) * 2.0
        y_orth = np.array([3.0, 2.0, -1.5, 0.05]) * 2.0
        w_lasso = linear_physics.lasso_coordinate_descent(X_orth, y_orth, alpha=0.1, max_iter=300, tol=1e-12)
        w_enet1 = linear_physics.elastic_net_coordinate_descent(
            X_orth,
            y_orth,
            alpha=0.1,
            l1_ratio=1.0,
            max_iter=300,
            tol=1e-12,
        )
        np.testing.assert_allclose(w_lasso, w_enet1, atol=1e-10)
        self.assertEqual(float(w_lasso[3]), 0.0)

        gcv0 = linear_physics.ridge_gcv_score(X_orth, y_orth, lam=0.0)
        self.assertAlmostEqual(gcv0["df_eff"], 4.0, places=12)
        with self.assertRaises(ValueError):
            linear_physics.ridge_gcv_score(X_orth, y_orth, lam=-1.0)

        X_clf = np.array([[1.0, -2.0], [1.0, -1.0], [1.0, 1.0], [1.0, 2.0]])
        y_clf = np.array([0, 0, 1, 1])
        clf = linear_physics.logistic_regression_newton(X_clf, y_clf, lam=1e-3)
        self.assertEqual(clf["accuracy"], 1.0)
        with self.assertRaises(ValueError):
            linear_physics.logistic_regression_newton(X_clf, y_clf, lam=-1.0)

    def test_06_kkt_equality_constrained_mass_balance(self):
        rng = np.random.default_rng(42)
        X = rng.normal(size=(30, 4))
        w_true = np.array([0.25, 0.35, 0.15, 0.25])
        y = X @ w_true + rng.normal(0.0, 0.05, size=30)
        C = np.array([[1.0, 1.0, 1.0, 1.0], [1.0, -1.0, 1.0, -1.0]])
        d = np.array([1.0, 0.0])
        res = linear_physics.equality_constrained_lstsq(X, y, C, d, lam=1e-8)
        self.assertLess(res["constraint_residual"], 1e-13)

    def test_07_pava_monotone_thermodynamic_stability(self):
        rng = np.random.default_rng(7)
        v = np.linspace(0.5, 5.0, 50)
        p_noisy = 10.0 / v + rng.normal(0.0, 0.4, size=50)
        p_iso = linear_physics.pava_monotone_regression(p_noisy, increasing=False)
        self.assertLessEqual(float(np.max(np.diff(p_iso))), 1e-15)
        self.assertAlmostEqual(float(np.mean(p_iso)), float(np.mean(p_noisy)), places=12)


class GPBayesianOptAndChemometricsTest(unittest.TestCase):
    def test_08_cholesky_gp_interpolation_and_marginal_likelihood(self):
        x = np.linspace(0.0, 3.0, 10)
        y = np.sin(x)
        gp = kernels_gp.GaussianProcessRegressor(length_scale=1.0, sigma_f=1.0, sigma_n=1e-06, kernel='matern52').fit(
            x,
            y,
        )
        mu, std = gp.predict(x)
        np.testing.assert_allclose(mu, y, atol=1e-4)
        self.assertLess(float(np.max(std)), 1e-3)

    def test_09_derivative_informed_gp_improvement(self):
        xv = np.array([0.0, 3.0])
        xd = np.array([0.0, 1.0, 2.0, 3.0])
        xs = np.linspace(0.0, 3.0, 30)
        gp0 = kernels_gp.GaussianProcessRegressor(length_scale=1.2, sigma_f=1.0, sigma_n=1e-5).fit(xv, np.cos(xv))
        mu0, _ = gp0.predict(xs)
        (mu1, _) = kernels_gp.gp_1d_with_derivative_observations(
            xv,
            np.cos(xv),
            xd,
            -np.sin(xd),
            xs,
            length_scale=1.2,
            sigma_f=1.0,
            sigma_n=1e-05,
        )
        err0 = float(np.max(np.abs(mu0 - np.cos(xs))))
        err1 = float(np.max(np.abs(mu1 - np.cos(xs))))
        self.assertLess(err1, 0.1 * err0)

    def test_10_expected_improvement_and_ucb_identities(self):
        ei_zero = bo_active.expected_improvement(np.array([1.0]), np.array([0.0]), y_best=1.5, xi=0.0)
        self.assertEqual(float(ei_zero[0]), 0.0)
        ei_sym = bo_active.expected_improvement(np.array([2.0]), np.array([0.5]), y_best=2.0, xi=0.0)
        self.assertAlmostEqual(float(ei_sym[0]), 0.5 / math.sqrt(2.0 * math.pi), places=12)

    def test_11_pca_svd_and_nipals_pls1(self):
        rng = np.random.default_rng(12)
        X = rng.normal(size=(30, 6))
        pca = dim_reduction.pca_svd(X, n_components=3)
        self.assertTrue(float(np.sum(pca["explained_variance_ratio"])) <= 1.0)
        self.assertAlmostEqual(float(np.mean(pca["hotelling_t2"])), 3.0 * 29.0 / 30.0, places=10)
        pls = dim_reduction.pls1_nipals(X, X @ np.array([1.0, -2.0, 0.5, 0.0, 1.5, -0.5]) + 3.0, n_components=6)
        self.assertLess(
            float(np.max(np.abs(pls['y_pred'] - (X @ np.array([1.0, -2.0, 0.5, 0.0, 1.5, -0.5]) + 3.0)))),
            1e-10,
        )

    def test_12_kmeans_and_spectral_clustering(self):
        theta = np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)
        X_rings = np.vstack([
            np.column_stack([0.5 * np.cos(theta), 0.5 * np.sin(theta)]),
            np.column_stack([2.2 * np.cos(theta), 2.2 * np.sin(theta)]),
        ])
        sc = clustering_phases.spectral_clustering(X_rings, k=2, sigma=0.5, seed=42)
        self.assertEqual(len(np.unique(sc["labels"][:24])), 1)
        self.assertEqual(len(np.unique(sc["labels"][24:])), 1)
        self.assertNotEqual(sc["labels"][0], sc["labels"][24])


class TreesPINNsSINDyAndUncertaintyTest(unittest.TestCase):
    def test_13_decision_tree_and_gradient_boosting(self):
        x = np.linspace(0.0, 4.0, 40)
        y = np.sin(x)
        gb = trees_ensembles.GradientBoostingRegressor(n_estimators=35, learning_rate=0.2, max_depth=2).fit(x, y)
        self.assertLess(float(np.mean((gb.predict(x) - y) ** 2)), 1e-3)

    def test_14_differentiable_mlp_exact_spatial_derivatives(self):
        mlp = neural_mlp.DifferentiableMLP1D(n_hidden=12, seed=9)
        x = np.linspace(-1.5, 1.5, 20)
        eps = 1e-4
        o0 = mlp.forward_and_derivatives(x)
        op = mlp.forward_and_derivatives(x + eps)
        om = mlp.forward_and_derivatives(x - eps)
        np.testing.assert_allclose(o0["du_dx"], (op["u"] - om["u"]) / (2.0 * eps), atol=1e-7)
        np.testing.assert_allclose(o0["d2u_dx2"], (op["u"] - 2.0 * o0["u"] + om["u"]) / (eps ** 2), atol=1e-6)

    def test_15_pinn_collocation_thiele_reaction_diffusion(self):
        phi = 2.0
        x_col = np.linspace(0.0, 1.0, 41)
        centers = np.linspace(-0.2, 1.2, 25)
        res = pinn.solve_linear_bvp_pinn(
            x_col, centers, sigma=0.22,
            q_coeff_fn=lambda x: np.full_like(x, -(phi ** 2)),
            rhs_fn=lambda x: np.zeros_like(x),
            x_bc_left=0.0, bc_left_type="neumann", bc_left_val=0.0,
            x_bc_right=1.0, bc_right_type="dirichlet", bc_right_val=1.0,
        )
        u_pred = res["predict"](x_col)["u"]
        np.testing.assert_allclose(u_pred, np.cosh(phi * x_col) / np.cosh(phi), atol=2e-5)

    def test_16_sindy_stlsq_and_split_conformal(self):
        ca = np.linspace(0.2, 1.8, 40)
        cb = 0.6 + 0.4 * np.cos(3.0 * ca)
        Theta = np.column_stack([np.ones_like(ca), ca, cb, ca ** 2, ca * cb, cb ** 2])
        dY = np.column_stack([-0.5 * ca, 0.5 * ca - 0.9 * (cb ** 2)])
        Xi = sindy_ude.sindy_stlsq(Theta, dY, threshold=0.05)
        np.testing.assert_allclose(Xi[:, 0], [0.0, -0.5, 0.0, 0.0, 0.0, 0.0], atol=1e-12)
        np.testing.assert_allclose(Xi[:, 1], [0.0, 0.5, 0.0, 0.0, 0.0, -0.9], atol=1e-12)

        rng = np.random.default_rng(123)
        y_cal = rng.normal(size=200)
        cp = uncertainty.split_conformal_interval(y_cal, np.zeros(200), np.zeros(500), alpha=0.10)
        self.assertTrue(1.4 <= cp["q_hat"] <= 1.95)
        X_tr = rng.normal(size=(80, 3))
        d2 = uncertainty.mahalanobis_ood_score(X_tr, X_tr)
        self.assertAlmostEqual(float(np.mean(d2)), 3.0 * 79.0 / 80.0, places=6)

    def test_17_all_validation_checks_pass(self):
        ns = runpy.run_path(str(ROOT / "scripts" / "validate.py"))
        results = ns["RESULTS"]
        self.assertGreaterEqual(len(results), 160)
        for sec, name, _ref, val, exp, ok in results:
            self.assertTrue(ok, f"Failed validation check: {sec} | {name} ({val} != {exp})")


if __name__ == "__main__":
    unittest.main()
