function [pyramid_matches, Di, Ds, info] = triangle_matching_with_info(Centroids, main_point, dx, dy, f, ep_deg, K_table, star_db)

    pyramid_matches = [];
    Di = [];
    Ds = [];

    info = init_info();
    info.ep_deg = ep_deg;

    if nargin < 8
        info.status = "fail_input_error";
        info.message = "triangle_matching_with_info 输入不足，需要 8 个输入参数。";
        return;
    end

    if size(Centroids,2) ~= 2
        info.status = "fail_input_error";
        info.message = "Centroids 必须是 Nx2 矩阵。";
        return;
    end

    num_stars = size(Centroids,1);
    info.num_obs_stars = num_stars;

    if num_stars < 3
        info.status = "fail_less_than_3";
        info.message = "星点少于3颗，无法匹配。";
        return;
    end

    Ds_all = centroids_to_observation_vectors_local(Centroids, main_point, dx, dy, f);

    found_any_candidate_pair = false;
    found_any_triangle_candidate = false;

    for i = 1:num_stars-2
        for j = i+1:num_stars-1
            for k = j+1:num_stars

                info.num_triangles_checked = info.num_triangles_checked + 1;

                angle_ij = acos(dot(Ds_all(:,i), Ds_all(:,j)));
                angle_ik = acos(dot(Ds_all(:,i), Ds_all(:,k)));
                angle_jk = acos(dot(Ds_all(:,j), Ds_all(:,k)));

                [pairs_ij, n_ij] = Possible_star_local(angle_ij, ep_deg, K_table);
                [pairs_ik, n_ik] = Possible_star_local(angle_ik, ep_deg, K_table);
                [pairs_jk, n_jk] = Possible_star_local(angle_jk, ep_deg, K_table);

                info.total_pair_candidates = info.total_pair_candidates + n_ij + n_ik + n_jk;
                info.max_pair_candidates_single_edge = max(info.max_pair_candidates_single_edge, max([n_ij, n_ik, n_jk]));

                if n_ij > 0 && n_ik > 0 && n_jk > 0
                    found_any_candidate_pair = true;
                else
                    continue;
                end

                candidate_triangles = [];
                pairs_jk_sorted = sort(pairs_jk, 2);

                for a = 1:n_ij
                    p_ij = pairs_ij(a,:);

                    for b = 1:n_ik
                        p_ik = pairs_ik(b,:);

                        common_i = intersect(p_ij, p_ik);
                        if numel(common_i) ~= 1
                            continue;
                        end

                        i_id = common_i(1);
                        j_id = setdiff(p_ij, i_id);
                        k_id = setdiff(p_ik, i_id);

                        if numel(j_id) ~= 1 || numel(k_id) ~= 1
                            continue;
                        end

                        edge_jk = sort([j_id, k_id]);

                        if any(all(pairs_jk_sorted == edge_jk, 2))
                            candidate_triangles = [candidate_triangles; i_id, j_id, k_id];
                        end
                    end
                end

                if isempty(candidate_triangles)
                    continue;
                end

                candidate_triangles = unique(candidate_triangles, 'rows');
                found_any_triangle_candidate = true;

                info.last_candidate_triangle_count = size(candidate_triangles,1);
                info.max_candidate_triangle_count = max(info.max_candidate_triangle_count, size(candidate_triangles,1));

                if num_stars == 3
                    if size(candidate_triangles,1) == 1
                        pyramid_matches = candidate_triangles(1,:);
                        Ds = Ds_all(:, [i, j, k]);

                        try
                            Di = ids_to_catalog_vectors_local(pyramid_matches, star_db);
                        catch
                            info.status = "fail_catalog_vector_error";
                            info.message = "matched_star_ids 中存在无效星ID或超出 star_db 范围。";
                            return;
                        end

                        info.status = "success_3star";
                        info.message = "三星唯一匹配成功。";
                        info.matched_obs_indices = [i, j, k];
                        info.matched_star_ids = pyramid_matches;
                        return;
                    else
                        info.status = "fail_triangle_not_unique";
                        info.message = "三星匹配不唯一。";
                        info.last_candidate_triangle_count = size(candidate_triangles,1);
                        return;
                    end
                end

                validated_matches = [];
                remaining_idx = setdiff(1:num_stars, [i, j, k]);

                for l_index = remaining_idx
                    angle_il = acos(dot(Ds_all(:,i), Ds_all(:,l_index)));
                    angle_jl = acos(dot(Ds_all(:,j), Ds_all(:,l_index)));
                    angle_kl = acos(dot(Ds_all(:,k), Ds_all(:,l_index)));

                    [pairs_il, n_il] = Possible_star_local(angle_il, ep_deg, K_table);
                    info.total_pair_candidates = info.total_pair_candidates + n_il;
                    info.max_pair_candidates_single_edge = max(info.max_pair_candidates_single_edge, n_il);

                    if n_il == 0
                        continue;
                    end

                    for t = 1:size(candidate_triangles,1)
                        i_id = candidate_triangles(t,1);
                        j_id = candidate_triangles(t,2);
                        k_id = candidate_triangles(t,3);

                        l_candidates = [];
                        for r = 1:n_il
                            pair_il = pairs_il(r,:);
                            if any(pair_il == i_id)
                                l_id = setdiff(pair_il, i_id);
                                if numel(l_id) == 1
                                    l_candidates = [l_candidates; l_id];
                                end
                            end
                        end

                        if isempty(l_candidates)
                            continue;
                        end

                        l_candidates = unique(l_candidates);

                        if j_id < 1 || j_id > star_db.max_id || k_id < 1 || k_id > star_db.max_id || ...
                           ~star_db.valid(j_id) || ~star_db.valid(k_id)
                            continue;
                        end

                        v_j = star_db.vecs(j_id, :).';
                        v_k = star_db.vecs(k_id, :).';

                        for m = 1:length(l_candidates)
                            l_id = l_candidates(m);

                            if l_id < 1 || l_id > star_db.max_id || ~star_db.valid(l_id)
                                continue;
                            end

                            v_l = star_db.vecs(l_id, :).';

                            angle_jl_actual = acos(dot(v_j, v_l));
                            angle_kl_actual = acos(dot(v_k, v_l));

                            if abs(rad2deg(angle_jl_actual - angle_jl)) <= ep_deg && ...
                               abs(rad2deg(angle_kl_actual - angle_kl)) <= ep_deg

                                validated_matches = [validated_matches;
                                                     i_id, j_id, k_id, l_id, i, j, k, l_index];
                            end
                        end
                    end
                end

                validated_matches = unique(validated_matches, 'rows');
                info.last_validated_match_count = size(validated_matches,1);
                info.max_validated_match_count = max(info.max_validated_match_count, size(validated_matches,1));

                if size(validated_matches,1) == 1
                    row = validated_matches(1,:);
                    pyramid_matches = row(1:4);

                    obs_idx = row(5:8);
                    Ds = Ds_all(:, obs_idx);

                    try
                        Di = ids_to_catalog_vectors_local(pyramid_matches, star_db);
                    catch
                        info.status = "fail_catalog_vector_error";
                        info.message = "matched_star_ids 中存在无效星ID或超出 star_db 范围。";
                        return;
                    end

                    info.status = "success_4star";
                    info.message = "第四星验证唯一匹配成功。";
                    info.matched_obs_indices = obs_idx;
                    info.matched_star_ids = pyramid_matches;
                    return;

                elseif size(validated_matches,1) > 1
                    info.status = "fail_fourth_not_unique";
                    info.message = "第四星验证后仍不唯一。";
                    return;

                else
                    if size(candidate_triangles,1) == 1
                        pyramid_matches = candidate_triangles(1,:);
                        Ds = Ds_all(:, [i, j, k]);

                        try
                            Di = ids_to_catalog_vectors_local(pyramid_matches, star_db);
                        catch
                            info.status = "fail_catalog_vector_error";
                            info.message = "matched_star_ids 中存在无效星ID或超出 star_db 范围。";
                            return;
                        end

                        info.status = "fallback_3star";
                        info.message = "第四星未通过验证，回退到三星匹配结果。";
                        info.matched_obs_indices = [i, j, k];
                        info.matched_star_ids = pyramid_matches;
                        return;
                    end
                end

            end
        end
    end

    if ~found_any_candidate_pair
        info.status = "fail_no_candidate_pair";
        info.message = "没有找到满足三条边的候选星对。";
    elseif ~found_any_triangle_candidate
        info.status = "fail_no_triangle_candidate";
        info.message = "找到候选星对，但未形成有效候选三角形。";
    else
        info.status = "fail_no_valid_match";
        info.message = "存在候选三角形，但未找到有效唯一匹配。";
    end
end

function info = init_info()
    info.status = "init";
    info.message = "";
    info.ep_deg = NaN;

    info.num_obs_stars = NaN;
    info.num_triangles_checked = 0;

    info.total_pair_candidates = 0;
    info.max_pair_candidates_single_edge = 0;

    info.last_candidate_triangle_count = 0;
    info.max_candidate_triangle_count = 0;

    info.last_validated_match_count = 0;
    info.max_validated_match_count = 0;

    info.matched_obs_indices = [];
    info.matched_star_ids = [];
end

function Ds = centroids_to_observation_vectors_local(Centroids, main_point, dx, dy, f)

    C = Centroids;
    C(:,1) = C(:,1) - main_point(1);
    C(:,2) = C(:,2) - main_point(2);

    d = sqrt((C(:,1) * dx).^2 + (C(:,2) * dy).^2 + f.^2);

    Ds = [-(C(:,1) * dx) ./ d, ...
          -(C(:,2) * dy) ./ d, ...
           f ./ d]';
end

function [possible_star_pairs, num_pairs] = Possible_star_local(angle_rad, ep_deg, K_table)

    possible_star_pairs = [];
    num_pairs = 0;

    if ~isfinite(angle_rad)
        return;
    end

    angle_deg = rad2deg(angle_rad);

    if angle_deg < 0.0026
        return;
    end

    a0 = K_table.a0;
    a1 = K_table.a1;
    K_vector = K_table.K_vector;
    sorted_distances_with_ids = K_table.sorted_distances_with_ids;

    idx_low  = floor(((angle_deg - ep_deg) - a0) / a1) + 1;
    idx_high = ceil(((angle_deg + ep_deg) - a0) / a1) + 1;

    idx_low  = max(1, min(numel(K_vector), idx_low));
    idx_high = max(1, min(numel(K_vector), idx_high));

    k_start = K_vector(idx_low) + 1;
    k_end   = K_vector(idx_high);

    k_start = max(1, min(size(sorted_distances_with_ids, 1), k_start));
    k_end   = max(1, min(size(sorted_distances_with_ids, 1), k_end));

    if k_end < k_start
        return;
    end

    possible_star_pairs = sorted_distances_with_ids(k_start:k_end, 2:3);
    num_pairs = size(possible_star_pairs, 1);
end

function Di = ids_to_catalog_vectors_local(matched_star_ids, star_db)

    ids = matched_star_ids(:);

    if any(ids < 1) || any(ids > star_db.max_id)
        error('matched_star_ids 超出 star_db 范围。');
    end

    if any(~star_db.valid(ids))
        error('matched_star_ids 中存在无效星ID。');
    end

    Di = star_db.vecs(ids, :).';
end
