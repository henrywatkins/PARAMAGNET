#include "solver/newton_solver.h"

#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <unsupported/Eigen/IterativeSolvers>

#include <algorithm>
#include <cmath>
#include <limits>

namespace pmagnet::solver {

class JacobianFreeOperator;

} // namespace pmagnet::solver

namespace Eigen::internal {

template <>
struct traits<pmagnet::solver::JacobianFreeOperator> : public traits<Eigen::SparseMatrix<double>> {
};

} // namespace Eigen::internal

namespace pmagnet::solver {

class JacobianFreeOperator : public Eigen::EigenBase<JacobianFreeOperator> {
  public:
    using Scalar = double;
    using RealScalar = double;
    using StorageIndex = int;
    using Index = Eigen::Index;
    enum {
        ColsAtCompileTime = Eigen::Dynamic,
        MaxColsAtCompileTime = Eigen::Dynamic,
        IsRowMajor = false
    };

    JacobianFreeOperator(const State& base_state, const State& target,
                         const Eigen::VectorXd& base_residual, const ResidualAssembler& assembler)
        : base_state_(base_state), target_(target), base_residual_(base_residual),
          assembler_(assembler), size_(base_residual.size()) {}

    [[nodiscard]] Index rows() const {
        return size_;
    }
    [[nodiscard]] Index cols() const {
        return size_;
    }

    template <typename Rhs>
    Eigen::Product<JacobianFreeOperator, Rhs, Eigen::AliasFreeProduct>
    operator*(const Eigen::MatrixBase<Rhs>& x) const {
        return Eigen::Product<JacobianFreeOperator, Rhs, Eigen::AliasFreeProduct>(*this,
                                                                                  x.derived());
    }

    template <typename Dest, typename Rhs>
    void scaleAndAddTo(Dest& dst, const Rhs& rhs, const Scalar& alpha) const {
        const double direction_norm = rhs.norm();
        const double state_norm = base_state_.values().norm();
        const double epsilon_numerator =
            std::sqrt(std::numeric_limits<double>::epsilon()) * (1.0 + state_norm);
        const double epsilon_denominator = std::max(direction_norm, 1.0e-14);
        const double epsilon = std::max(epsilon_numerator / epsilon_denominator, 1.0e-14);

        State perturbed(base_state_);
        perturbed.values().noalias() += epsilon * rhs;
        const Eigen::VectorXd perturbed_residual = assembler_.evaluate(perturbed, target_);
        const Eigen::VectorXd jacobian_vector = (perturbed_residual - base_residual_) / epsilon;

        dst.noalias() += alpha * jacobian_vector;
    }

  private:
    const State& base_state_;
    const State& target_;
    const Eigen::VectorXd& base_residual_;
    const ResidualAssembler& assembler_;
    Index size_;
};

} // namespace pmagnet::solver

namespace Eigen::internal {

template <typename Rhs>
struct generic_product_impl<pmagnet::solver::JacobianFreeOperator, Rhs, SparseShape, DenseShape,
                            GemvProduct>
    : generic_product_impl_base<pmagnet::solver::JacobianFreeOperator, Rhs,
                                generic_product_impl<pmagnet::solver::JacobianFreeOperator, Rhs>> {
    using Scalar = typename Product<pmagnet::solver::JacobianFreeOperator, Rhs>::Scalar;

    template <typename Dest>
    static void scaleAndAddTo(Dest& dst, const pmagnet::solver::JacobianFreeOperator& lhs,
                              const Rhs& rhs, const Scalar& alpha) {
        lhs.scaleAndAddTo(dst, rhs, alpha);
    }
};

} // namespace Eigen::internal

namespace pmagnet::solver {

namespace {

constexpr std::size_t kMaxBacktrackingSteps = 8;

} // namespace

NewtonSolver::NewtonSolver(const SimulationConfig& config) : config_(config), assembler_(config) {}

SolveResult NewtonSolver::solve(const Grid& grid, const State& previous,
                                const State& laser_state) const {
    SolveResult result{State(grid), 0, 0.0};
    State target(grid);
    assembler_.build_target(grid, previous, laser_state, target);

    result.next_state.values() = previous.values();
    result.next_state.laser_values() = laser_state.laser_values();

    for (std::size_t iteration = 0; iteration < config_.solver.max_nonlinear_iterations;
         ++iteration) {
        const Eigen::VectorXd residual = assembler_.evaluate(result.next_state, target);
        result.residual_norm = residual.norm();
        result.nonlinear_iterations = iteration + 1;
        if (result.residual_norm <= config_.solver.nonlinear_tolerance) {
            break;
        }

        const JacobianFreeOperator jacobian(result.next_state, target, residual, assembler_);
        Eigen::GMRES<JacobianFreeOperator, Eigen::IdentityPreconditioner> linear_solver;
        linear_solver.setTolerance(config_.solver.linear_tolerance);
        linear_solver.setMaxIterations(static_cast<int>(config_.solver.max_linear_iterations));
        linear_solver.compute(jacobian);
        const Eigen::VectorXd delta = linear_solver.solve(-residual);
        if (linear_solver.info() != Eigen::Success || !delta.allFinite()) {
            break;
        }

        double alpha = config_.solver.damping;
        bool accepted = false;

        for (std::size_t step = 0; step <= kMaxBacktrackingSteps; ++step) {
            State trial_state(result.next_state);
            trial_state.values().noalias() += alpha * delta;
            const Eigen::VectorXd trial_residual = assembler_.evaluate(trial_state, target);
            const double trial_norm = trial_residual.norm();
            if (trial_norm < result.residual_norm) {
                result.next_state = std::move(trial_state);
                result.residual_norm = trial_norm;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }

        if (!accepted) {
            break;
        }
    }

    return result;
}

} // namespace pmagnet::solver
