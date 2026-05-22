function phiOut = applyLocalZRows(phi, sites)
phiOut = phi;
sites = sites(:).';
for site = sites
    phiOut(site, 2) = -phiOut(site, 2);
end
end
