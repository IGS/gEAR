# Clone template VM to other project areas

In the gear project area, there is an "instance-template" VM that serves as a golden VM that can be used to spawn off new instances of gEAR. It is vital to ensure this VM is updated with the latest code, packages, etc before starting this process.  This image does not have any mountable disks on it.

To clone a VM across GCP projects, the best practice for a "golden VM" pattern is to create a **Custom Image** in the source project, share IAM permissions on that image, and then launch the new instance in the target project.

## Using a Custom Image (Recommended for Golden VMs)

Creating a Custom Image captures the boot disk state and allows you to spin up multiple identical instances across projects.

**Before making the image:** it copies everything on the boot disk, including `gear.ini`, SSH keys, tokens and the database. Remove those from the template VM first, and create new ones on each copy. Never make an image from a server that may have been compromised. To build a server from nothing instead, see [New server setup](../setup/new_server.md).

### Common values

SOURCE_ZONE=us-east1-b
MACHINE_TYPE=c4-highmem-8

### 1. Stop the Source Instance

To ensure data consistency on the boot disk:

```bash
gcloud compute instances stop instance-template \
    --project=SOURCE_PROJECT_ID \
    --zone=SOURCE_ZONE

```

### 2. Create a Custom Image from the Boot Disk

Create an image using the boot disk of `instance-template`:

```bash
gcloud compute images create golden-vm-image \
    --source-disk=instance-template \
    --source-disk-zone=SOURCE_ZONE \
    --project=SOURCE_PROJECT_ID

```

### 3. Share the Image with the Target Project / User (SKIP if you have these roles)

THIS ONLY WORKS IF YOU HAVE ADMIN RIGHTS TO GRANT ROLES - you may have to request this from @jorvis or @vfelix

Grant the **Compute Image User** role (`roles/compute.imageUser`) on the source project to either your account or the Compute Engine service account of the target project:

```bash
# Share with a specific user:
gcloud projects add-iam-policy-binding SOURCE_PROJECT_ID \
    --member="user:your-email@example.com" \
    --role="roles/compute.imageUser"

# OR share with the Target Project's Default Compute Service Account:
# (Format: TARGET_PROJECT_NUMBER-compute@developer.gserviceaccount.com)
gcloud projects add-iam-policy-binding SOURCE_PROJECT_ID \
    --member="serviceAccount:TARGET_PROJECT_NUMBER-compute@developer.gserviceaccount.com" \
    --role="roles/compute.imageUser"

```

### 4. Create the New VM in the Target Project

Use a [service account with limited access](../setup/new_server.md#service-account-with-limited-access) in the target project. Without `--service-account`, the VM uses the project's default account, which often has far more access than gEAR needs.

Reference the image in the source project using its full resource path (`projects/SOURCE_PROJECT_ID/global/images/IMAGE_NAME`):

```bash
gcloud compute instances create cloned-vm-instance \
    --project=TARGET_PROJECT_ID \
    --zone=TARGET_ZONE \
    --machine-type=MACHINE_TYPE \
    --service-account=LIMITED_SERVICE_ACCOUNT \
    --scopes=cloud-platform \
    --image=projects/SOURCE_PROJECT_ID/global/images/golden-vm-image

```
