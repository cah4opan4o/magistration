function check_stage7_reference
%CHECK_STAGE7_REFERENCE Повторяет расчёт и сравнивает блок A с архивом аудита.
% Эталон остаётся неизменным. Новый каталог и метрики выводятся в консоль.
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
runs = fullfile(root,'отчёт','результаты','runs');
ref = load(fullfile(runs,'stage7_0_16dB_R20_8a8ea4ef','nmse_snr.mat'));
out = tempname(runs);
state = rng;
restore = onCleanup(@() rng(state));
test_receiver;
run_stage7('numReal',20,'seed',42,'nSymbolsAn',150,'N',64,'Ncp',16, ...
    'M',4,'numPilots',8,'fDnorm',0.005,'tauRmsSamples',1, ...
    'snrDbGrid',0:2:16,'outputRoot',out);
files = dir(fullfile(out,'*','nmse_snr.mat'));
assert(isscalar(files),'Ожидался один новый MAT-файл.');
result = load(fullfile(files.folder,files.name));
fprintf('REFERENCE %s / %s\n',ref.matlabVersion,ref.revision);
fprintf('REPLAY %s / %s\n',result.matlabVersion,result.revision);
fprintf('OUTPUT %s\n',files.folder);
for key = {'methods','snrDb','numReal','nSym'}
    name = key{1};
    assert(isequal(ref.(name),result.(name)),'Различается поле %s',name);
end
for key = {'N','Ncp','M','numPilots','fDnorm','tauRmsSamples','seed','useMMSE','continuousDelay'}
    name = key{1};
    assert(isequal(ref.cfg.(name),result.cfg.(name)),'Различается cfg.%s',name);
end
for key = {'nmseRuns','accA'}
    name = key{1};
    a = ref.(name);
    b = result.(name);
    assert(isequal(size(a),size(b)) && all(isfinite(b(:))));
    fprintf('DELTA %s %s max=%.17g different=%d\n',name,mat2str(size(a)), ...
        max(abs(a(:)-b(:))),nnz(a~=b));
end
assert(isequal(ref.accA,result.accA) && isequal(ref.nmseRuns,result.nmseRuns), ...
    'Расчёт отличается от эталона. Проверьте конфигурацию и среду.');
disp('PASS check_stage7_reference');
end
