function [dy, rates] = sefd_grid_rhs(~, y, p)
% SEFD_GRID_RHS Shared ODE drift and optional stochastic transition rates.
% State order: [S(:); E(:); F(:); D(:)]. Only E moves.
% ode45 uses dy; sde45 also requests rates, avoiding duplicate model equations.
    U = reshape(y, p.nr, p.nc, 4);
    S = U(:,:,1); E = U(:,:,2); F = U(:,:,3);
    infection = p.beta .* S .* F ./ max(p.Ncell, 1);
    progress = p.sigma .* E;
    removal = (p.delta + p.removal) .* F;
    if nargout < 2
        movement = p.DE .* laplacian_faces(E,p.Kv,p.Kh,p.dx);
    else
        % The stochastic solvers also need each signed face transfer.
        v = (p.DE/p.dx^2) .* p.Kv;
        h = (p.DE/p.dx^2) .* p.Kh;
        % Positive face flux points down/right; each flow enters its neighbour.
        moveV = v .* (E(1:end-1,:) - E(2:end,:));
        moveH = h .* (E(:,1:end-1) - E(:,2:end));
        movement = zeros(p.nr, p.nc);
        if p.nr>1
            movement(1:end-1,:) = movement(1:end-1,:) - moveV;
            movement(2:end,:) = movement(2:end,:) + moveV;
        end
        if p.nc>1
            movement(:,1:end-1) = movement(:,1:end-1) - moveH;
            movement(:,2:end) = movement(:,2:end) + moveH;
        end
    end
    dS = -infection;
    dE = infection - progress + movement;
    dF = progress - removal;
    dD = removal;
    dy = [dS(:); dE(:); dF(:); dD(:)];
    if nargout > 1
        rates.infection = infection;
        rates.progress = progress;
        rates.removal = removal;
        rates.moveV = moveV;
        rates.moveH = moveH;
        % Variance of two independent, opposite directed movement channels.
        rates.varianceV = v .* (E(1:end-1,:) + E(2:end,:));
        rates.varianceH = h .* (E(:,1:end-1) + E(:,2:end));
    end
end
