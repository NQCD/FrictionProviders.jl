struct ACEfrictionODF{M,U} <: FrictionModels.TensorialFriction
    "ACEfriction model object"
    predictor::M
    "Gamma ACEds function"
    gamma::Function
    "NQCD structure"
    structure::NQCBase.Structure
    "Units"
    friction_unit::U
    friction_atoms::Union{Vector{Int}, Colon}
    friction_scaling::Float64
    ndofs::Int
end

@deprecate ACEdsODF(x) ACEfrictionODF(x)

"""
    ACEfrictionODF(model, gamma, atoms_julip; friction_unit=u"ps^-1")

ACEfriction.jl tensorial electronic friction provider.

# Arguments

## predictor
This is the `ACEfriction.FrictionModel` used to predict the friction tensor.

## gamma
The function used to evaluate the friction tensor from the model using the ACEfriction model and JuLIP Atoms as an input.

Set this to `ACEfriction.Gamma` unless you need a custom function to postprocess your friction tensor before it is used in dynamics.

## structure

A copy of the structure you're evaluating friction on, as a `NQCBase.Structure`.
This should contain the same atoms and positions, in the same order as your Dynamics Simulation if you are using the model for dynamics.
If you are using isotopes, their atomic masses need to be correctly set within this structure to receive the correct friction.

## friction_unit

The unit in which the ACEfriction model predicts the friction tensor. By default, this is a relaxation rate tensor in inverse ps.

## friction_scaling

Enables scaling of the entire friction tensor by an arbitrary value.

"""
function ACEfrictionODF(model, gamma, structure; friction_unit=u"ps^-1", friction_atoms = :, friction_scaling::Float64 = 1.0)
    ACEfrictionODF(model, gamma, structure, friction_unit, friction_atoms, friction_scaling, size(structure.positions, 1))
end

"""
    get_friction_matrix(model::ACEfrictionODF, R::AbstractMatrix, friction_atoms::AbstractVector, cutoff::Float64)

get_friction_matrix uses an `ACEfrictionODF` model to predict the friction matrix for `friction_atoms` and return it for just those atoms.

This behaviour is different to NQCModels.friction!, which returns friction for the whole system, not just `friction_atoms`.
"""
function NQCModels.FrictionModels.get_friction_matrix(model::ACEfrictionODF, R::AbstractMatrix)
    model.structure.positions .= R
    friction =
        zeros(
            eltype(R),
            length(model.friction_atoms)*model.ndofs,
            length(model.friction_atoms)*model.ndofs
        )
    friction .= reinterpret(
        Matrix,
        Matrix(model.gamma(model.predictor, NQCBase.System(model.structure))[model.friction_atoms, model.friction_atoms])
    )
    # Friction scaling
    friction .*= model.friction_scaling
    # Strip to atomic units
    @. friction = austrip(friction * model.friction_unit)
    # Multiply on mass matrix in individual steps to keep array sizes down.
    sqrt_mass = repeat(
        sqrt.(
            model.structure.atoms.masses::AbstractVector{<:Real},
        ),
        inner = model.ndofs,
    )
    friction .*= sqrt_mass
    friction .*= sqrt_mass'
    # Friction now returned in mass-weighted atomic units.
    return friction
end

export get_friction_matrix
