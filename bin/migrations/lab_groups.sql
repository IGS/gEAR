-- Schema changes for lab groups: users create groups, others join with a group's join code, and
--  each member chooses which of their own datasets, collections and gene lists the group can see.
-- Brings an existing gear_portal database in line with create_schema.sql.
--
-- Usage: mysql -u <user> -p gear_portal < bin/migrations/lab_groups.sql
-- Undo:  mysql -u <user> -p gear_portal < bin/migrations/lab_groups_rollback.sql
--
-- Existing groups and their members are kept. Before this change, being in a group showed you every
--  dataset and gene list its other members owned. Now nothing is shared with a group until its owner
--  adds it, so no datasets are added to dataset_group_membership here. Collections and gene lists
--  already shared with a group (layout_group_membership, gene_cart_group_membership) stay shared.

-- Group names and descriptions can hold any character users type
ALTER TABLE ggroup
    MODIFY label VARCHAR(255) CHARACTER SET utf8mb4 COLLATE utf8mb4_unicode_ci NOT NULL,
    ADD COLUMN description TEXT CHARACTER SET utf8mb4 COLLATE utf8mb4_unicode_ci,
    ADD COLUMN join_code VARCHAR(20),
    ADD COLUMN pi_user_id INT,
    ADD COLUMN date_created DATETIME DEFAULT CURRENT_TIMESTAMP,
    ADD UNIQUE KEY uk_ggroup_join_code (join_code),
    ADD CONSTRAINT fk_ggroup_pi_user FOREIGN KEY (pi_user_id) REFERENCES guser(id) ON DELETE SET NULL;

-- Existing groups get no join code here: their manager makes one from the Groups page when needed.

-- Remove duplicate memberships (keeping the first) so each pair can be unique
DELETE ugm FROM user_group_membership ugm
       JOIN user_group_membership keep
         ON keep.user_id = ugm.user_id AND keep.group_id = ugm.group_id AND keep.id < ugm.id;
DELETE lgm FROM layout_group_membership lgm
       JOIN layout_group_membership keep
         ON keep.layout_id = lgm.layout_id AND keep.group_id = lgm.group_id AND keep.id < lgm.id;
DELETE gcgm FROM gene_cart_group_membership gcgm
       JOIN gene_cart_group_membership keep
         ON keep.gene_cart_id = gcgm.gene_cart_id AND keep.group_id = gcgm.group_id AND keep.id < gcgm.id;

ALTER TABLE user_group_membership
    ADD COLUMN date_joined DATETIME DEFAULT CURRENT_TIMESTAMP,
    ADD UNIQUE KEY uk_user_group (user_id, group_id);

ALTER TABLE layout_group_membership
    ADD COLUMN date_added DATETIME DEFAULT CURRENT_TIMESTAMP,
    ADD UNIQUE KEY uk_layout_group (layout_id, group_id);

ALTER TABLE gene_cart_group_membership
    ADD COLUMN date_added DATETIME DEFAULT CURRENT_TIMESTAMP,
    ADD UNIQUE KEY uk_gene_cart_group (gene_cart_id, group_id);

-- Datasets shared with a group. latin1, like dataset.id, which the foreign key needs.
CREATE TABLE dataset_group_membership (
       id             INT PRIMARY KEY AUTO_INCREMENT,
       dataset_id     VARCHAR(50) NOT NULL,
       group_id       INT NOT NULL,
       date_added     DATETIME DEFAULT CURRENT_TIMESTAMP,
       UNIQUE KEY uk_dataset_group (dataset_id, group_id),
       FOREIGN KEY (dataset_id) REFERENCES dataset(id) ON DELETE CASCADE,
       FOREIGN KEY (group_id) REFERENCES ggroup(id) ON DELETE CASCADE
) ENGINE=INNODB DEFAULT CHARSET=latin1;
