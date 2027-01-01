-- Undoes bin/migrations/lab_groups.sql. Datasets shared with groups are lost.
--  The old code shows group members each other's datasets again once it is deployed.
--
-- Usage: mysql -u <user> -p gear_portal < bin/migrations/lab_groups_rollback.sql

DROP TABLE IF EXISTS dataset_group_membership;

ALTER TABLE gene_cart_group_membership
    DROP INDEX uk_gene_cart_group,
    DROP COLUMN date_added;

ALTER TABLE layout_group_membership
    DROP INDEX uk_layout_group,
    DROP COLUMN date_added;

ALTER TABLE user_group_membership
    DROP INDEX uk_user_group,
    DROP COLUMN date_joined;

ALTER TABLE ggroup
    DROP FOREIGN KEY fk_ggroup_pi_user,
    DROP INDEX uk_ggroup_join_code,
    DROP COLUMN date_created,
    DROP COLUMN pi_user_id,
    DROP COLUMN join_code,
    DROP COLUMN description;
