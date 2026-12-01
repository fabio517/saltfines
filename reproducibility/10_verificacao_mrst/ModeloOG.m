classdef ModeloOG < GenericBlackOilModel
% Black-oil O/G com disgas e vapoil, sem fase agua. A unica diferenca para GenericBlackOilModel e um piso de 1e-12 em rv:
% ThreePhaseBlackOilModel.initStateAD trata as celulas com sO = 0 e rv = 0 (gas perfeitamente seco) num ramo que le a
% saturacao de agua, que nao existe num modelo O/G, e para com erro de indice. O piso (rvSat e da ordem de 1e-3) evita o ramo.
    methods
        function model = ModeloOG(varargin)
            model = model@GenericBlackOilModel(varargin{:});
        end
        function [state, report] = updateState(model, state, problem, dx, forces)
            [state, report] = updateState@GenericBlackOilModel(model, state, problem, dx, forces);
            state.rv = max(state.rv, 1e-12);
        end
    end
end
