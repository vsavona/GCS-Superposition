function tf = isParallelAvailable()
tf = false;
try
    tf = license("test", "Distrib_Computing_Toolbox") && ~isempty(ver("parallel"));
catch
    tf = false;
end
end
