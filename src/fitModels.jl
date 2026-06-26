
# -------------------------- Model definitions -----------------------
abstract type ModelShape end
mutable struct LogisticModel <: ModelShape 
    γ::Float64
    t0::Float64
    x0::Float64
    xF::Float64
    LogisticModel() = new(0.1, 1.,0.1, 0.5)
end
mutable struct MaxAdjustedLogisticModel <: ModelShape
    γ::Float64
    t0::Float64
    x0::Float64
    xF::Float64
    MaxAdjustedLogisticModel() = new(0.1, 1., 0.1, 0.25)
end
mutable struct ConstantModel <: ModelShape
    γ::Float64
    x::Float64
    ConstantModel() = new(0., 0.1)
end

abstract type ExpansionType end
struct PositiveExpansion <: ExpansionType end
struct NegativeExpansion <: ExpansionType end
struct NullExpansion <: ExpansionType end

abstract type SamplingType end
struct BinomialSampling <: SamplingType end
mutable struct BetaBinomialSampling <: SamplingType
    α::Float64
end
BetaBinomialSampling() = BetaBinomialSampling(1E4)

struct ModelFit{S<:ModelShape, E<:ExpansionType, M<:SamplingType}
    shape::S
    expansion::E
    sampling::M
end
# ModelFit(shape, exp) = ModelFit{typeof(shape), typeof(exp)}(shape, exp)
ModelFit(shape, exp) = ModelFit{typeof(shape), typeof(exp), BinomialSampling}(shape, exp, BinomialSampling())
ModelFit(shape, exp, sampler) = ModelFit{typeof(shape), typeof(exp), typeof(sampler)}(shape, exp, sampler)

# --------------------------- Initial values ---------------------------
# b0[1]=t0, b0[2]=γ
function setInitialParamsMLE!(model::ModelFit{LogisticModel, PositiveExpansion, BinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 20.
    model.shape.γ = 0.1
    model.shape.x0 = 1/(2Nf)
    return [model.shape.t0, model.shape.γ]
end

# b0[1]=t0, b0[2]=γ, b0[3]=x0
function setInitialParamsMLE!(model::ModelFit{LogisticModel, NegativeExpansion, BinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 1.
    model.shape.γ = -1.
    model.shape.x0 = vaf_t[1]< 0.49 ? vaf_t[1] : 0.49
    return [model.shape.t0, model.shape.γ, model.shape.x0]
end

# b0[1]=t0, b0[2]=γ, b0[3]=BetaBinomal(alpha)
function setInitialParamsMLE!(model::ModelFit{LogisticModel, PositiveExpansion, BetaBinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 20.
    model.shape.γ = 0.1
    model.shape.x0 = 1/(2Nf)
    return [model.shape.t0, model.shape.γ, model.sampling.α]
end
# b0[1]=t0, b0[2]=γ, b0[3]=x0, b0[4]=BetaBinomal(alpha)
function setInitialParamsMLE!(model::ModelFit{LogisticModel, NegativeExpansion, BetaBinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 1.
    model.shape.γ = -1.
    model.shape.x0 = vaf_t[1]< 0.49 ? vaf_t[1] : 0.49
    return [model.shape.t0, model.shape.γ, model.shape.x0, model.sampling.α]
end

# b0[1]=t0, b0[2]=γ, b0[3]=xF
function setInitialParamsMLE!(model::ModelFit{MaxAdjustedLogisticModel, PositiveExpansion, BinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 20.
    model.shape.γ = 0.5
    model.shape.x0 = 1/(2Nf)
    model.shape.xF = 0.25
    return [model.shape.t0, model.shape.γ, model.shape.xF]
end

# b0[1]=t0, b0[2]=γ, b0[3]=x0, b0[4]=xF
function setInitialParamsMLE!(model::ModelFit{MaxAdjustedLogisticModel, NegativeExpansion, BinomialSampling}, _t, vaf_t, Nf)
    model.shape.t0 = 20.
    model.shape.γ = -0.5
    model.shape.x0 = vaf_t[1]
    model.shape.xF = 0.4
    return [model.shape.t0, model.shape.γ, model.shape.x0, model.shape.xF]
end

# b0[1]=x0, 
function setInitialParamsMLE!(model::ModelFit{ConstantModel, NullExpansion, BinomialSampling}, _t, vaf_t, Nf)
    model.shape.γ = 0
    model.shape.x = vaf_t[1]< 0.5 ? vaf_t[1] : 0.49
    return [model.shape.x,]
end

# b0[1]=x0, b0[2]=BetaBin(alpha)
function setInitialParamsMLE!(model::ModelFit{ConstantModel, NullExpansion, BetaBinomialSampling}, _t, vaf_t, Nf)
    model.shape.γ = 0
    model.shape.x = vaf_t[1]< 0.5 ? vaf_t[1] : 0.49
    return [model.shape.x, model.sampling.α]
end

# ----------------------- Box constraints for MLE ------------------------
function boundsMLE(model::ModelFit{LogisticModel, PositiveExpansion, BinomialSampling}, _t, vaf_t)
    # b0[1]=t0, b0[2]=γ
    ([-100, 0],
    [_t[1], 5])
end

function boundsMLE(model::ModelFit{LogisticModel, NegativeExpansion, BinomialSampling}, _t, vaf_t)
    # b0[1]=t0, b0[2]=γ, b0[3]=x0
    ([-10, -10, 0],
    [_t[1], 0, 0.4999999])
end

function boundsMLE(model::ModelFit{LogisticModel, PositiveExpansion, BetaBinomialSampling}, _t, vaf_t)
    # b0[1]=t0, b0[2]=γ, b0[3]=BetaBin(alpha)
    ([-100, 0, 0.01],
    [_t[1], 5, 1E8])
end

function boundsMLE(model::ModelFit{LogisticModel, NegativeExpansion, BetaBinomialSampling}, _t, vaf_t)
    # b0[1]=t0, b0[2]=γ, b0[3]=x0, b0[4]=BetaBin(alpha)
    ([-10, -10, 0, 0.01],
    [_t[1], 0, 0.4999999, 1E8])
end

function boundsMLE(model::ModelFit{MaxAdjustedLogisticModel, PositiveExpansion, BinomialSampling}, _t, vaf_t)
    # b0[1]=t0, b0[2]=γ, b0[3]=xF
    ([0, 0, 1E-3],
    [_t[1], 2, 0.4999999])
end

function boundsMLE(model::ModelFit{ConstantModel, NullExpansion, BinomialSampling}, _t, vaf_t)
    # b0[1]=x
    ([0,],
    [0.4999999,])
end

function boundsMLE(model::ModelFit{ConstantModel, NullExpansion, BetaBinomialSampling}, _t, vaf_t)
    # b0[1]=x, b0[2]=BetaBin(alpha)
    ([0, 0.01],
    [0.4999999, 1E8])
end



# ------------------ linear constraints for MLE -----------------
function constraintsMLE(model::ModelFit{MaxAdjustedLogisticModel, NegativeExpansion, BinomialSampling}, _t)
    # b0[1]=t0, b0[2]=γ, b0[3]=x0, b0[4]=xF
    constraintF(res, x, p) = (res .= [x[1], x[2], x[3], x[4], x[3] - x[4]]) # constraint function
    return (
        constraintF,
        [0, -10, 0, 0, -0.5], # lower constraint
        [_t[1], 0, 0.48, 0.49, -0.01] # upper constraint
    )
end

# ------------------------- growth functions -------------------------
function fLogModel(t,β,model::ModelFit{LogisticModel, PositiveExpansion, S} where S<:SamplingType)
    fLogistic(t, β[1], β[2], model.shape.x0, 0.5)
end

function fLogModel(t,β,model::ModelFit{LogisticModel, NegativeExpansion, S} where S<:SamplingType)
    fLogistic(t, β[1], β[2], β[3], 0.5)
end

function fLogModel(t,β,model::ModelFit{MaxAdjustedLogisticModel, PositiveExpansion, S} where S<:SamplingType)
    fLogistic(t, β[1], β[2], model.shape.x0, β[3])
end

function fLogModel(t,β,model::ModelFit{MaxAdjustedLogisticModel, NegativeExpansion, S} where S<:SamplingType)
    fLogistic(t, β[1], β[2], β[3], β[4])
end

function fLogModel(t,β,model::ModelFit{ConstantModel, NullExpansion, S} where S<:SamplingType)
    β[1]
end

# --------------------- parameter adjustment methods ---------------------------
function addFitParams!(model::ModelFit{LogisticModel, PositiveExpansion, BinomialSampling}, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
end
function addFitParams!(model::ModelFit{LogisticModel, PositiveExpansion, BetaBinomialSampling}, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
    model.sampling.α = _β[3]
end
function addFitParams!(model::ModelFit{LogisticModel, NegativeExpansion, BinomialSampling}, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
    model.shape.x0 = _β[3]
end
function addFitParams!(model::ModelFit{LogisticModel, NegativeExpansion, BetaBinomialSampling}, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
    model.shape.x0 = _β[3]
    model.sampling.α = _β[4]
end
function addFitParams!(model::ModelFit{MaxAdjustedLogisticModel, PositiveExpansion, S} where S<:SamplingType, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
    model.shape.xF = _β[3]
end
function addFitParams!(model::ModelFit{MaxAdjustedLogisticModel, NegativeExpansion, S} where S<:SamplingType, _β)
    model.shape.t0 = _β[1]
    model.shape.γ = _β[2]
    model.shape.x0 = _β[3]
    model.shape.xF = _β[4]
end
function addFitParams!(model::ModelFit{ConstantModel, NullExpansion, BinomialSampling}, _β)
    model.shape.x = _β[1]
end
function addFitParams!(model::ModelFit{ConstantModel, NullExpansion, BetaBinomialSampling}, _β)
    model.shape.x = _β[1]
    model.sampling.α = _β[2]
end

# -------------------------- model names ---------------------------
function modelName(model::ModelFit)
    if typeof(model)<:ModelFit{LogisticModel, PositiveExpansion, S} where S<:SamplingType
        return "positive logistic"
    end
    if typeof(model)<:ModelFit{LogisticModel, NegativeExpansion, S} where S<:SamplingType
        return "negative logistic"
    end
    if typeof(model)<:ModelFit{MaxAdjustedLogisticModel, PositiveExpansion, S} where S<:SamplingType
        return "positive logistic"
    end
    if typeof(model)<:ModelFit{MaxAdjustedLogisticModel, NegativeExpansion, S} where S<:SamplingType
        return "negative logistic"
    end
    if typeof(model)<:ModelFit{ConstantModel, NullExpansion, S} where S<:SamplingType
        return "constant"
    end
end

function modelShapeFromName(shape::String)
    if shape=="positive logistic"
        return LogisticModel
    end
    if shape=="negative logistic"
        return LogisticModel
    end
    if shape=="constant"
        return ConstantModel
    end
end

function createModelFromName(model::String, sampling::String)
    if model=="positive logistic" && sampling=="binomial"
        return ModelFit(LogisticModel(), PositiveExpansion(), BinomialSampling())
    elseif model=="negative logistic" && sampling=="binomial"
        return ModelFit(LogisticModel(), NegativeExpansion(), BinomialSampling())
    elseif model=="constant" && sampling=="binomial"
        return ModelFit(ConstantModel(), NullExpansion(), BinomialSampling())
    elseif model=="positive logistic" && sampling=="beta binomial"
        return ModelFit(LogisticModel(), PositiveExpansion(), BetaBinomialSampling())
    elseif model=="negative logistic" && sampling=="beta binomial"
        return ModelFit(LogisticModel(), NegativeExpansion(), BetaBinomialSampling())
    elseif model=="constant" && sampling=="beta binomial"
        return ModelFit(ConstantModel(), NullExpansion(), BetaBinomialSampling())
    end
end