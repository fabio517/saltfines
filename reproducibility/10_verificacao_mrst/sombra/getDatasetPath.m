function pth = getDatasetPath(name, varargin) %#ok<INUSD>
% Sombra de getDatasetPath do MRST, so para termo.m: pvtBrineWithCO2BlackOil chama getDatasetPath('co2labmit') mesmo quando
% nao grava nada, e o original tentaria baixar o conjunto de dados. Aqui nada e baixado nem gravado.
    pth = tempdir;
end
